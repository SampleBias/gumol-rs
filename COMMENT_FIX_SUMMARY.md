# Comment Style Fix in kernels.rs

## Issue
Lines 37-38 in `gumol-gpu/src/kernels.rs` used inconsistent comment style.

## Original Code (Line 37)
```cuda
double r = sqrt(r2);
if (r < 1e-10) continue;  /* Avoid division by zero for overlapping particles */
double inv_r = 1.0 / r;
```

## Problem
- Used C-style multi-line comment (`/* ... */`) instead of CUDA/C++ single-line style (`//`)
- Inconsistent with rest of the codebase which consistently uses `//` for comments
- Makes code harder to read and maintain

## Fixed Code (Line 37)
```cuda
double r = sqrt(r2);
if (r < 1e-10) continue;  // Avoid division by zero for overlapping particles
double inv_r = 1.0 / r;
```

## Benefits
1. **Consistency**: Now matches all other comments in the file (lines 35-36, 39, 42, 59, etc.)
2. **Readability**: Unified comment style is easier to scan
3. **Best Practices**: Modern CUDA/C++ code prefers `//` for single-line comments
4. **Code Style**: Follows Rust/CUDA community conventions

## Verification
```bash
$ cargo build --package gumol-gpu
   Compiling gumol-gpu v0.1.0
    Finished `dev` [unoptimized + debuginfo] target(s) in 0.21s
```

✅ Build successful with no errors

## File Changed
- `gumol-gpu/src/kernels.rs` - Line 37 (comment style)

## Status
✅ **COMPLETE** - Comment style is now consistent throughout the file
