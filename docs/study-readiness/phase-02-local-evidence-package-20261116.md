# Scoped Phase 2 evidence package — 16 November 2026

This is a **local staging copy**, not an independent backup. It is stored in
`dev_archive/generated/phase2-evidence-package-20261116-v1/` on the same
filesystem as the source data. It contains the matched-water recovery, membrane
pilot and constraint-order control outputs, their principal input files, the
retained reference environment, candidate source and the accepted-restart
control. It is a scoped package, not a complete archive of all Phase 2 work.

| Archive | SHA-256 |
| --- | --- |
| `scoped-evidence.tar` | `a01a6b49c19d61dff9e7d056a0bccc98a0b4debb633e7164db461565b4538866` |
| `supplement.tar` | `ec8ebb24dbf457e8bae837926612e35595e647ff6702a0b0085f6a30f4bcc565` |
| `historical-water-sources.tar` | `074e05eec3c180ac1b7bb7da346153831a15f19e2dbd23933553c92331662aae` |
| `accepted-restart.tar` | `331c179e3b4c14ebb6fe8fa683260dab7594f67d66924d40081d2d96d6e554fb` |

The first creation command's `tar --verify` failed: its final `-C /tmp` caused
comparison of earlier members in the wrong directory. The archive was then
listed successfully, and separate `tar --compare` calls from the repository
and `/tmp` succeeded for their respective members. The supplement and accepted
restart archives passed `tar --verify` directly. The historical tar was
created with `git archive` from `d2ac3c72cb7cbbdcd20cc2b676dc937ebe7ec489`;
all ten archived historical source-file hashes match the water manifest.

Against the five selected manifests, the first archive omitted 65 distinct
recorded input paths; all 65 were present and matched their recorded hashes,
and are in the supplement. An audit of all input paths found ten historical
water source files and one membrane-pilot constraint source differed from the
current tree. The historical archive contains the matching versions. The
branched-reference protocol's current text differs from its original run
bytes; the recorded original copy is included. The scoped control manifests
otherwise had matching input hashes. These checks do not establish provenance,
restore the full software environment on another host, or verify the closure
of every transitive dependency. The environment includes an absolute Python
symlink and requires a compatible system interpreter and libraries.

Recorded output checks in this session: matched-water case outputs 66/66,
pilot 38/38, membrane control 76/76, membrane pressure 24/24, branched
reference 66/66, and accepted restart 13/13. These are hash checks, not
independent repetitions of the simulations or analyses.

An unmounted separate disk labelled `STORAGE2TB` was visible in the device
inventory. A noninteractive `udisksctl mount --block-device /dev/sdb1`
attempt failed with a filesystem or mount error; no copy was made and no
filesystem repair was attempted. Its availability and suitability for backup
remain unverified. Mount, copy, and verify the archive hashes at an authorized durable destination;
keep the local originals until recovery has been demonstrated. A second copy
on the same disk does not satisfy that objective.
