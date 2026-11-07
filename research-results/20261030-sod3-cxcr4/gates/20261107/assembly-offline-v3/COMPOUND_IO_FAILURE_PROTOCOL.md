# Persistent and compound wrapped-analysis I/O failures

Purpose: exercise the existing wrapped, multiaxis offline-analysis fixture when
an analysis error is followed by a failure while publishing its failed record.
The Linux-only interposer targets one designated output directory. It marks
all injected calls over an inherited pipe; it is never loaded into verification
or retry commands.

Cases, specified before execution:

1. Fail report hard-link publication with EACCES, then fail the failed-record
   write with ENOSPC, its file sync with EIO, its rename with EIO, or its
   directory sync with EIO (four independent runs).
2. Persistently fail every attempted temporary-report write with ENOSPC,
   including any writer cleanup retry, and then fail either the failed-record
   write or its file sync with EIO (two independent runs). Require at least
   two report-write injections so persistence is actually exercised.

For every case, require evidence that the first and second injected faults
occurred in order, one structured JSON error and exit code 3. Inspect only the
published record as authoritative: the first three link cases and both
persistent cases should leave it prepared; the failed-record directory-sync
case should leave it failed. A temporary file is not authoritative. All six
records must fail offline verification. Verification and a rejected retry in
the same directory must leave the file tree unchanged; a fresh sibling retry
must complete, pass verification with all four pins, and match the baseline
report bytes. Input source files, the baseline and the interposer must remain
unchanged.

Record whether each distinct injected OS error appears in the JSON response.
If the initial response loses one, preserve the observation, then correct the
reporting and repeat these same cases with both errors required. A failed
record directory sync can leave a visible failed record without proving it is
durable. This is a deterministic syscall experiment, not a real full-disk,
power-loss, hostile-writer or concurrent-process test. Digest pins provide
local consistency, not authenticated provenance or scientific validation.

## Observation and correction

The first execution found that all six JSON responses retained only the second
error, although the original error was present in the attempted failed record.
Its historical evidence is saved as `compound-io-failure-initial.json`; its
source hashes refer to the pre-correction tree. The implementation was changed
to include both errors when writing the failure record fails. The same cases
and acceptance criteria were then rerun with both messages required.
The historical JSON's reproduction command omitted its actual
`--allow-missing-primary` option; its recorded option field is true.
