# Repository Amber PME tighter-accuracy follow-up

After the order-6, 0.5 Å repository PME comparison failed at requested
accuracy 1e-5, rerun the same three related POPC states with accuracies 1e-9
and 1e-10. Use the same pinned executable, Amber inputs, OpenMM Reference
energies and forces, order, cutoff, spacing, bounds and per-process resource
caps as the failed comparison. Verify all source, executable, fixture and
reference hashes against the original report before running, and preserve
both the original failure and all follow-up outputs.

Require every energy and force component at both tighter settings to satisfy
the original limits, with valid reference convergence, finite output and no
timeout. Require the selected splitting parameter to increase from the
original 1e-5 value through 1e-9 to 1e-10 in each case. Record each individual
error, number of failing components, timings, per-process RSS and parameters;
do not require errors to decrease monotonically or change the original
failed decision. These are engineering checks on the same three correlated
cropped states and shared Amber inputs. Passing them does not establish an
optimal PME setting, pressure virial, independent force-field conversion,
GPU use, membrane sampling or a production ensemble.
