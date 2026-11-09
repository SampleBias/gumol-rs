# PME interpolation-order follow-up

After the fourth-order spacing follow-up failed its finest force criterion,
test the corrected research candidate at the original 0.5 Å target spacing
with orders 4, 6 and 8 on the neutral, +1 e and -1 e states from the earlier
static comparison. Use the same direct-Ewald reference, cutoff, accuracy and
limits, with a 90-second, 2 GiB virtual-address-space limit per process.
These synthetic particles are unbonded and have no special pairs; the probe
replaces the Amber-imported solver to select an order and therefore does not
audit imported PME exclusions or scaling. Require the order-4 neutral output
to reproduce the original 0.5 Å output within 1e-8 in reported units. Require
orders 6 and 8 to meet all earlier energy, force and diagonal-virial limits
for all three charges and require the order-4 neutral force control to fail.
Record all observations and failures. Do not change the previous failures or
claim a universally adequate order, grid, pressure or production setting.
