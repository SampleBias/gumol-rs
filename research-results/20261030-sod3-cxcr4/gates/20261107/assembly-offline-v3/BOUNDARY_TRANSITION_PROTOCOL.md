# Recorded between-frame boundary transition

Declare this follow-up before running it. Reuse the three-component, 20-frame,
three-selection recorded analysis fixture and settings from the multiselection
protocol at both 30 K and 300 K. Move the two atoms of component 2 to the
centered x boundary, at 15.0005 Å in the same physical image, retaining their
other coordinates. Their initial wrapped representation differs by one box.
This position was chosen after examining the earlier seeded fixture's motion;
this is a targeted follow-up, not a blind prediction of crossing frequency.
Keep all other inputs, seeds, output schedule, selections and limits unchanged.

Require the actual recorded trajectory, decoded independently through G96,
to show the mass-weighted center of component 2 pass from above +15 Å to
below +15 Å between adjacent frames, as well as its representative atom cross
the same plane. Verify the component's reconstructed coordinates using the
same independent bounded-image enumeration as the prior fixture. Record the
frame numbers, unwrapped coordinates and independently calculated centered-cell
image indices on each side. The controlled integrator does not wrap coordinates
on output; distinguish a continuous coordinate crossing from a box-length jump
in the recorded file. Fail if the crossing is absent or cannot be resolved from
the serialized trajectory.

Analyze and verify the exact recorded TRR via the version-3 workflow and
compare every Rg, RMSD and RMSF against the same independent reference and
declared tolerances as the prior multiselection test. As a separate reference
control, reimage decoded coordinates into the centered cell and check that the
independent reconstruction reproduces the same root-relative coordinates.
This derived control is not the recorded offline analysis and does not prove
that the workflow handled an image jump in its source TRR. Record source,
protocol, inputs, executable and output hashes. Keep generated trajectories
outside the repository. This is a synthetic software diagnostic, not a
scientific study, independent simulation, or no-jump trajectory validation.

## Post-observation closer-start control

In the first 30 K run, the component center crossed +15 Å but its representative
atom remained above the plane for all 20 recorded frames. That condition does
not satisfy the original representative-crossing requirement. Retain both
original 15.0005 Å conditions and report their actual outcomes. After this
observation, add a second pair of runs at both temperatures with the component
atoms starting at 15.0001 Å in the same physical image. Keep all other inputs,
seeds, schedule, pin checks and comparison limits unchanged. Require both the
component center and representative atom to cross in each added run. Label the
closer-start pair post-observation rather than presenting it as part of the
original prospective fixture.

The closer-start 300 K run subsequently showed that the component center had
already passed the boundary before the first saved frame, so that condition
does not meet the between-frame requirement. Retain and report it as partial;
the original 300 K run and the closer-start 30 K run are checked separately.
