# Pipeline Inspection Analyzer (C++17 + Java)

![CI](https://github.com/gsriya/pipeline-inspection-analyzer/actions/workflows/ci.yml/badge.svg)

An end-to-end prototype of the software behind an in-line inspection (ILI) run: take raw
magnetic-flux-leakage-style sensor data from a tool travelling through a pipe, find the
girth welds and metal-loss anomalies, size them, apply an interaction rule, assess them with
**ASME B31G and modified B31G**, and turn the results into a ranked **dig list**.

The signal processing and assessment are in **C++17**. The dig planner is in **Java 21**.
Both have unit tests and run on every push in GitHub Actions.

> **Honest scope:** the inspection data is **synthetic**, from a simplified MFL model I wrote
> so every result can be scored against known truth. It is not real tool data, and the
> response thresholds are example values, not any operator's policy.

## What it does

```
raw sensor grid (600 m x 96 sensors, 11.5M samples)
  -> per-sensor median baseline          remove sensor gain differences
  -> girth weld detection                a ring that lights >= 90% of sensors
  -> anomaly detection                   threshold + flood fill, wraps round the pipe
  -> spike rejection                     single-sample glitches discarded
  -> sizing (calibrated)                 length, width, depth (% of wall)
  -> interaction rule                    flaws within 6t combine into one
  -> B31G / modified B31G                burst pressure and ERF
  -> location                            joint no., distance from upstream weld, o'clock
  -> Java DigPlanner                     nearby actions grouped into excavation sites
```

Calibration works like a pull-test on a spool with machined defects. One run (seed 99) with
known defects is used to fit raw measurements to true sizes. That fit is then applied, unchanged,
to the five scored runs.

## Results (5 runs, 3 km of pipe, `docs/results.json`)

| Measure | Result |
|---|---|
| Metal-loss defects detected | **185 / 185** (all 92 of depth >= 40% wall) |
| False calls | **0**, with 1,000 injected sensor spikes |
| Girth welds found | **247 / 247** |
| Depth sized within ±10% of wall | **88.6%** (mean error 4.9% wall) |
| Length mean error | 2.6 mm |
| Speed | ~300 ms per 600 m run, about 40 million samples/s on 1 core |

### The safety trade-off I found

The linear calibration **under-sizes the deepest flaws** by about 6–8% of wall. Without a
tolerance, only 3 of the 10 truly >= 80% deep flaws were called REPAIR. So the assessment
adds a **10% wall sizing tolerance** to measured depth (conservative, configurable with `--tol`).

| Setting | >= 80% deep flaws called REPAIR | REPAIR calls | SCHEDULE calls |
|---|---|---|---|
| No tolerance | 3 / 10 | 20 | 41 |
| +10% wall tolerance | **9 / 10** | 41 | 45 |

The cost is roughly twice as many REPAIR calls. The one still missed is a **17 mm wide** pit,
narrower than the ~20 mm sensor pitch, so the tool under-reads it. That limit is a sensor
resolution problem, not something to tune away in code.

## Example output

`results/anomalies.csv`, one row per anomaly:

```
id,chainage_m,joint,from_weld_m,clock,depth_pct,assessed_depth_pct,length_mm,...,erf,action
1,179.41,15,10.38,2:26,68,78,150,...,1.394,REPAIR
```

`results/dig_list.md` (Java) groups actionable anomalies within 3 m into one dig and ranks
sites: REPAIR first, then by worst ERF.

## Run it

```bash
cmake -S . -B build && cmake --build build -j2
ctest --test-dir build                 # 19 C++ unit tests
./build/pia run --seed 1 --out results # analyse one 600 m run
./build/pia eval --runs 5              # score against truth -> docs/results.json

javac -d out java/*.java
java -ea -cp out DigPlannerTest        # 6 Java tests
java -cp out DigPlanner results/anomalies.csv results/dig_list.md
```

## Assessment details

- Pipe: 610 mm OD, 9.5 mm wall, API 5L X52 (SMYS 359 MPa), MAOP 7.0 MPa
- **Modified B31G (0.85 dL):** flow stress = SMYS + 69 MPa, Folias factor
  M = sqrt(1 + 0.6275z − 0.003375z²) for z <= 50, else 0.032z + 3.3, where z = L²/(Dt)
- **Original B31G:** flow stress 1.1 SMYS, 2/3 dL area, long-flaw form when z > 20
- ERF = MAOP / (0.72 × predicted burst pressure). REPAIR if ERF >= 1 or depth >= 80% wall;
  SCHEDULE if ERF >= 0.9 or depth >= 60%; otherwise MONITOR

Unit tests check, among other things: intact-pipe burst pressure, that deeper and longer flaws
are weaker, that the two Folias branches meet at z = 50, a flaw that wraps from sensor 95 to 0
is one feature, welds are not reported as metal loss, and the 6t interaction rule.

## What I would do next

1. Depth-dependent calibration so deep flaws are not under-sized in the first place
2. Profile-based (RSTRENG effective area) assessment instead of box length × max depth
3. Run-to-run matching to estimate corrosion growth rates between inspections
4. Stream the data in chunks so a 100 km run fits in fixed memory
5. A Java service in front of the dig planner for integrity engineers to review and sign off

## Layout

```
include/pia/pia.hpp   types and API
src/simulate.cpp      synthetic ILI run (welds, defects, gain, noise, spikes)
src/detect.cpp        baseline, welds, flood fill, sizing, calibration
src/assess.cpp        interaction, B31G, modified B31G, ERF, location
src/main.cpp          CLI: run / eval
tests/tests.cpp       C++ unit tests
java/DigPlanner.java  dig list planner (+ DigPlannerTest.java)
```

Built by Sriya Gurrawar (MSc Cloud Computing, University of East London).
