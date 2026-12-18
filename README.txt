Tested with Python 3.12, NumPy 2.3.5 and mpmath 1.3.0. Enable assertions.
From this directory:
sha256sum -c SHA256SUMS
sh checks/replay.sh > fresh.log
cmp fresh.log verified.log
Theorem 1: left/verify.py, central/audit.py 23, bridge/run.py and bridge/check.py.
Kernel regression: central/discrete.py. Theorem 2: gap.py and example.py.
Script paths above are relative to checks/. Theorem 2 is proved analytically.
Additional DM30 audit (bridge diagnostic updated in DM31) from the package root, using SciPy 1.17.0 for bridge_alt only.
python3 stop.py
python3 crossing.py
python3 bridge_alt.py
Compare to stop.log, cross.log and bridge.log respectively. The last diagnostic
regenerates alt.csv (49 rows by 11 columns, in the same order as table.log).
Floating diagnostic values can vary slightly. The 7 original checks are separate.

DM31 supplementary checks from package root, assertions enabled:
python3 reverse.py > reverse.fresh && cmp reverse.fresh reverse.log
python3 compare.py > compare.fresh && cmp compare.fresh compare.log
rc2-table.log is checks/bridge/table.log from the previous RC2 archive.

DM32 supplementary check from the package root, Python standard library:
python3 decision.py > decision.fresh && cmp decision.fresh decision.log

DM33 supplementary exact arithmetic diagnostics (Python standard library):
python3 demand.py > demand.fresh && cmp demand.fresh demand.log

DM34 all-price checks (Python standard library):
python3 global.py > global.fresh && cmp global.fresh global.log

DM35 rational checks (Python standard library):
python3 scale.py > scale.fresh && cmp scale.fresh scale.log

DM36 rational checks and binary simulation (Python standard library):
python3 cert.py > cert.fresh && cmp cert.fresh cert.log
Assertions use rational arithmetic. Decimal diagnostics are informational.

DM37 rational margin checks for Theorem 14 (standard library):
python3 strip.py > strip.fresh && cmp strip.fresh strip.log

DM38 strict purchase comparison (Python standard library):
python3 block.py > block.fresh && cmp block.fresh block.log
python3 prefix.py > prefix.fresh && cmp prefix.fresh prefix.log
The concrete prefix table is illustrative. The interval argument is in Theorem 15.

DM39 polynomial lower bound and local upper bound (standard library):
python3 poly.py > poly.fresh && cmp poly.fresh poly.log
This checks rational margins, not the full analytic proof.
