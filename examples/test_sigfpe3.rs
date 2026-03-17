fn main() {
    eprintln!("Step 0: Before any chemfiles call...");
    
    // Try the most basic chemfiles operation
    eprintln!("Step 1: Creating chemfiles::Frame...");
    let frame = gumol_core::sys::chfl_frame_new();
    eprintln!("  Frame created (or not).");
}
