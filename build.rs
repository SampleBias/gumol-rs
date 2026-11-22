use std::path::Path;
use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let output = Command::new("git").args(args).output().ok()?;
    if !output.status.success() {
        return None;
    }
    String::from_utf8(output.stdout).ok()
}

fn main() {
    let mut version = env!("CARGO_PKG_VERSION").to_string();
    println!("cargo:rerun-if-changed=build.rs");
    if Path::new(".git").exists() {
        // Commits on the current branch update its ref while HEAD stays symbolic.
        let paths = git(&[
            "rev-parse",
            "--git-path",
            "HEAD",
            "--git-path",
            "refs",
            "--git-path",
            "packed-refs",
            "--git-path",
            "reftable",
        ]);
        if let Some(paths) = paths {
            for path in paths.lines().filter(|path| Path::new(path).exists()) {
                println!("cargo:rerun-if-changed={path}");
            }
        }
        if let Some(description) = git(&["describe", "--always"]) {
            version.push('-');
            version.push_str(description.trim());
        }
    }
    println!("cargo:rustc-env=GUMOL_FULL_GIT_VERSION={version}");
}
