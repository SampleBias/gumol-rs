use std::ffi::OsStr;
use std::io::Read;
use std::path::{Component, Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

fn absolute(path: &Path, cwd: &Path) -> PathBuf {
    let joined = if path.is_absolute() {
        path.to_path_buf()
    } else {
        cwd.join(path)
    };
    let mut result = PathBuf::new();
    for component in joined.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                result.pop();
            }
            other => result.push(other.as_os_str()),
        }
    }
    result
}

pub fn select(paths: Vec<PathBuf>, requested: Option<&str>, cwd: &Path) -> Result<PathBuf, String> {
    let paths: Vec<_> = paths.iter().map(|p| absolute(p, cwd)).collect();
    if let Some(requested) = requested {
        let selected = absolute(Path::new(requested), cwd);
        return if paths.iter().filter(|p| **p == selected).count() == 1 {
            Ok(selected)
        } else {
            Err(format!(
                "--view-output must select exactly one configured trajectory: {}",
                selected.display()
            ))
        };
    }
    match paths.as_slice() {
        [only] => Ok(only.clone()),
        [] => Err("no supported trajectory output configured (XYZ, PDB or DCD)".into()),
        _ => Err(format!(
            "multiple trajectory outputs configured; select one with --view-output: {}",
            paths.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ")
        )),
    }
}

pub fn discover(name: &OsStr) -> Result<PathBuf, String> {
    let path = Path::new(name);
    let candidates: Vec<PathBuf> = if path.components().count() > 1 || path.is_absolute() {
        vec![path.to_path_buf()]
    } else {
        std::env::split_paths(&std::env::var_os("PATH").unwrap_or_default())
            .map(|p| p.join(path))
            .collect()
    };
    candidates
        .into_iter()
        .find(|p| {
            let Ok(metadata) = p.metadata() else {
                return false;
            };
            if !metadata.is_file() {
                return false;
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                metadata.permissions().mode() & 0o111 != 0
            }
            #[cfg(not(unix))]
            {
                true
            }
        })
        .ok_or_else(|| {
            format!(
                "cannot find executable {:?}; install gumol-viz on PATH or set --viz-executable",
                name
            )
        })
}

fn run_json(
    executable: &Path,
    args: &[&OsStr],
    timeout: Duration,
) -> Result<serde_json::Value, String> {
    let mut child = Command::new(executable)
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("could not start gumol-viz: {e}"))?;
    let mut stdout = child.stdout.take().unwrap();
    let mut stderr = child.stderr.take().unwrap();
    let out = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = stdout.read_to_end(&mut v);
        v
    });
    let err = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = stderr.read_to_end(&mut v);
        v
    });
    let start = Instant::now();
    let status = loop {
        match child.try_wait() {
            Ok(Some(status)) => break Ok(status),
            Ok(None) if start.elapsed() < timeout => std::thread::sleep(Duration::from_millis(20)),
            Ok(None) => {
                let _ = child.kill();
                let _ = child.wait();
                break Err(format!("gumol-viz timed out after {} seconds", timeout.as_secs()));
            }
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                break Err(format!("waiting for gumol-viz failed: {e}"));
            }
        }
    };
    let status = status?;
    let stdout = out.join().map_err(|_| "viewer stdout reader failed")?;
    let stderr = err.join().map_err(|_| "viewer stderr reader failed")?;
    let parsed: Result<serde_json::Value, _> = serde_json::from_slice(&stdout);
    if !status.success() {
        return Err(format!(
            "gumol-viz exited {status}: {} {}",
            parsed
                .as_ref()
                .ok()
                .and_then(|v| v.get("message"))
                .and_then(|v| v.as_str())
                .unwrap_or(""),
            String::from_utf8_lossy(&stderr).trim()
        ));
    }
    let value = parsed.map_err(|e| format!("invalid gumol-viz JSON: {e}"))?;
    if value.get("schema_version").and_then(|v| v.as_u64()) != Some(1)
        || value.get("status").and_then(|v| v.as_str()) != Some("ok")
    {
        return Err(format!("gumol-viz returned an unsupported or unsuccessful response: {value}"));
    }
    if value.get("atoms").and_then(|v| v.as_u64()).unwrap_or(0) == 0
        || value.get("frames").and_then(|v| v.as_u64()).unwrap_or(0) == 0
    {
        return Err("gumol-viz reported zero or invalid atom/frame counts".into());
    }
    Ok(value)
}

pub fn handoff(
    exe: &Path,
    output: &Path,
    topology: Option<&str>,
    play: bool,
    screenshot: Option<&str>,
    timeout: Duration,
) -> Result<(), String> {
    let mut validate = vec![
        OsStr::new("--validate"),
        OsStr::new("--quiet"),
        OsStr::new("--output-format"),
        OsStr::new("json"),
    ];
    if let Some(t) = topology {
        validate.extend([OsStr::new("--topology"), OsStr::new(t)]);
    }
    validate.push(output.as_os_str());
    let result = run_json(exe, &validate, timeout)?;
    if result.get("needs_topology").and_then(|v| v.as_bool()) == Some(true) {
        return Err("gumol-viz requires a matching topology; use --view-topology".into());
    }
    if let Some(image) = screenshot {
        let mut args = vec![
            OsStr::new("--screenshot"),
            OsStr::new(image),
            OsStr::new("--output-format"),
            OsStr::new("json"),
        ];
        if let Some(t) = topology {
            args.extend([OsStr::new("--topology"), OsStr::new(t)]);
        }
        args.push(output.as_os_str());
        let result = run_json(exe, &args, timeout)?;
        if result.get("screenshot").and_then(|v| v.as_str()).is_none()
            || !Path::new(image).is_file()
        {
            return Err("gumol-viz did not report a written screenshot".into());
        }
        eprintln!("Viewer screenshot saved: {image}");
    } else {
        let mut command = Command::new(exe);
        if play {
            command.arg("--play");
        }
        if let Some(t) = topology {
            command.args(["--topology", t]);
        }
        command
            .arg(output)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|e| format!("could not launch gumol-viz: {e}"))?;
        eprintln!("Viewer launched for {}; rendering is not yet confirmed", output.display());
    }
    Ok(())
}
