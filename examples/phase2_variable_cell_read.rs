// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
//! Decode a bounded experimental trajectory for separate comparison.
use serde_json::json;
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 2);
    let mut reader = chemfiles::Trajectory::open(&args[1], 'r').expect("trajectory");
    assert_eq!(reader.nsteps(), 100, "frame count");
    let mut frames = Vec::new();
    for _ in 0..100 {
        let mut frame = chemfiles::Frame::new();
        reader.read(&mut frame).expect("trajectory frame");
        assert_eq!(frame.size(), 4);
        let chemfiles::Property::Double(time_ps) = frame.get("time").expect("time") else {
            panic!("time type")
        };
        frames.push(json!({"step":frame.step(),"time_ps":time_ps,"positions":frame.positions(),
            "velocities":frame.velocities().expect("velocities"),"cell":frame.cell().matrix()}));
    }
    println!("{}", json!({"schema_version":1,"frames":frames}));
}
