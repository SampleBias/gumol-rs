# TIP3P GPU diagnostic threshold follow-up

The [first strict GPU attempt](tip3p-gpu-trajectory-1fs.json) stopped before
integration because the 342-atom fixture is below the selected GPU profile's
500-atom performance threshold. Preserve that result. For this diagnostic
only, explicitly set the existing compute-capability 7.5 GPU profile's
minimum atom threshold to 342, leaving its FP64 kernels and other settings
unchanged. Repeat the same device-required 1 and 2 fs comparisons, strict
fallback rejection, counters, limits and resource bounds from the original
protocol. This override does not change the default profile or select a
production setting, and GPU/CPU agreement does not erase the failed
independent-reference trajectories.
