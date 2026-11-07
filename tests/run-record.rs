// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

// Exercise the binary's private file-identity helpers without exposing CLI
// policy as part of the public library API.
#[allow(dead_code)]
#[path = "../src/run_record.rs"]
mod run_record;
