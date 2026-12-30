# QTRT delivery in the runnable HeLa cell

**Keep direct delivery as the default. Retain folding and RNA transit as independent experimental options.** The assumed ten-minute folding step delays the TGT response to restored QTRT1 loading by 11.7 minutes. It slightly worsens the measured pulse fit. QTRT2 was already available at chain completion. The RNA option shifts recovery by about an hour, with little effect on uninterrupted growth. None of these data calibrate a folding or processing rate.

[Repeatable porting steps](porting.md) · [Equations and checks](mechanism.md) · [Parameters](results/parameters.json) · [Source map](sources.md) · [Experimental design](protocol.md)

## Run from the HeLa checkout root

```sh
export PYTHONPATH=src:. PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
py=../sc03/.venv/bin/python
out=$(mktemp -d)
"$py" -B -m calibration.hela.qtrt_integration --workers 3 \
  --plot-python python3 --output "$out/comparison"
echo "$out/comparison"
```

The solver uses NumPy and SciPy. Omit `--plot-python python3` if that interpreter lacks Matplotlib. For the short comparison add `--only pulse recovery observed --quick`. Use a fresh output directory. For a single integrated trajectory use the [shared CLI](../../../runs/hela/README.md) with `--qtrt-delivery boundless`. Add `--qtrt-rna processed` to run both options together.

## Pulse and controls

250,000 cells in 2 mL received 10 nM free queuine. The controls act on both subunits. Percentages below are modified Asn tRNA, except for the last column, which compares cumulative residues with the intact arm at 16 h.

| Delivery | Intact 4 h | Intact 8 h | Loading off 8 h | Catalysis off 8 h | Residues with catalysis off |
|---|---:|---:|---:|---:|---:|
| Direct | 23.730% | 96.429% | 95.267% | 1.424% | −0.6342% |
| QTRT1 folding | 23.686% | 96.407% | 95.254% | 1.424% | −0.6340% |

Committed ribosomes finish when loading stops. Existing enzyme sustains exchange. With neutral decoding the residue effect of disabling catalysis falls below 0.000001% in both variants. These are simulated controls. [All controls](results/controls.csv) · [Pulse plot](results/pulse.png) · [Full time courses](results/pulse.csv.gz)

The [Zhang](../data/zhang/) 4 h reading is **96.97%**. Over 108 post-dose readings the mean absolute error grows from 8.1131 to 8.1167 percentage points. Folding worsens all six 10 nM series. At 1 µM it improves His, total modified Asp and Q-only Tyr. RNA transit alone changes the pooled error by less than 0.00001 points. The [Singh](../data/live_transfer/) 72 h glucose fold-change and ratio errors stay at 0.28847 and 0.20164 log₂ units. Both experiments were visible during development. [Matched data](results/observed.png) · [Series errors](results/trajectories.csv) · [Scores](results/scores.csv)

## Recovery after a 20 h interruption

The modeled effective chain half-lives are 20.01 and 15.67 h. Interrupt one gene before dosing, then split the same evolving state into resumed and continued interruption arms. Give both and an age-matched uninterrupted control the same pulse. Times are hours from restoration to half the difference between uninterrupted and continued interruption. This differs from the time to replace half of the initial deficit.

| Interrupted step | Direct | Folding | RNA transit | Both |
|---|---:|---:|---:|---:|
| QTRT1 loading | 12.925 | 13.120 | — | 13.119 |
| QTRT2 loading | 13.000 | 12.998 | — | 12.998 |
| QTRT1 transcription | 19.123 | 19.322 | 20.082 | 20.281 |
| QTRT2 transcription | 17.039 | 17.034 | 18.187 | 18.183 |

Dashes denote unrun combinations. After QTRT1 loading resumes, completed chains reach half-response in 0.68 min, assembly-ready chains in 7.93 min with folding. QTRT2 takes 0.71 min for both. After transcription resumes, span alone gives RNA arrival half-times of 5.50 and 14.53 min. Processing and export extend these to 54.53 and 64.49 min. [Recovery data](results/recovery.csv) · [Time courses](results/restart.csv.gz) · [RNA timing](results/timing.png)

![Resuming production after a single-gene interruption](results/recovery.png)

## Where to resume

The largest discrepancy is upstream of the late plateau. Even saturating the modeled enzyme with queuine from the measured 3 h starting point caps Asn at 93.36% at 4 h. The [joint constraints](requirements.md) also show that one fixed His/Asn preference cannot track the central readings under full access, even allowing arbitrary common supply. The [displayed gels](gels/) support a rapid shift, with limited quantitative precision.

Prioritize replicate uncertainty and substrate-specific access before changing the common rate or importing more production delays. Preserve [the current observation masks](evidence.py), [initialization sensitivity](results/startup.csv) and [capacity comparison](results/capacity.png) across refactors. The original shared configuration, source checkout, prior forecasts and published scorecard remain separate.
