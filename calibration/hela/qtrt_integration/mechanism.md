# Chain accounting and the timing comparison

## Where the delay enters

The [source map](sources.md) distinguishes transferred rules from measured quantities. One HeLa U is 0.94 amol per cell, about 566,081 chains. Time is in hours. The direct cell has 223 state variables. Folding adds one and processed RNA adds twelve. Span alone adds two.

[Program.demand and Program.flux](../../../runs/hela/expression.py) already account for ribosomes, ATP, protein mass, chain incorporation and turnover. Divide completed QTRT1 chains per cell per hour by chains per U to get the input B. The [immature subset](../../../runs/hela/qtrt.py) follows

```
dI/dt = B − (folding + intrinsic loss + growth) I
ready flux = folding × I
accessible = accessible fraction × (total − immature)
signed free = accessible − assembled
total = immature + inaccessible mature + signed free + assembled
```

For QTRT2, I is zero and ready flux equals completion throughout. The [cell](../../../runs/hela/cell.py) pairs the nonnegative parts of the free amounts at 2 per U per hour. Complex loss uses the faster intrinsic subunit loss plus growth. Each complex binds one chain of each kind. The same active TGT serves four [tRNA substrates](../../../runs/hela/queuine.py). Each exchange consumes a free base and releases guanine through [salvage](../../../runs/hela/salvage.py). Modified fractions feed codon residence and translation demand. The folding wait assumes equal loss of immature and mature chains and no separate folding cost.

The reference production and total exit rates set initial immature occupancy. With 98,409 QTRT1 and 79,765 QTRT2 chains, about 565 QTRT1 chains await folding. Balancing pairing against loss shifts active TGT from 0.106191 to 0.105911 U (−0.264%). The paired fractions remain close across [alternative abundance ratios](assembly/balance.csv). Only about 42% of the four-hour TGT difference comes from its initial shift. Continued immature occupancy accounts for most of the rest. An all-mature start gives 23.713% modified Asn at four hours. [Attribution](results/attribution.csv) · [Folding rate sweep](results/folding_rates.csv)

## Revision after the first RNA runs

The two [optional message paths](../../../runs/hela/qtrt_rna.py) preserve the existing usable RNA, ribosomes and protein amounts. New recruitment compensates for dilution on the way to cytosolic arrival. Stage occupancy equals input divided by forward rate plus growth. A transcription block stops new entry while in-flight transcripts finish. The processed path assumes buffered machinery and implicit nucleotide and energy costs.

The initial implementation filled the transit stages for the unrestricted reference demand. At inoculation it supplied 2.914 and 5.663 copies per cell per hour while the regulated shared cell requested 2.810 and 5.547. That mismatch produced a small apparent improvement. Initializing from the unperturbed regulated request removes it. The earlier start remains available with `--qtrt-rna-start reference`. [Preparation ages](results/startup.csv) · [Clock sensitivities](results/clock_transfer.csv) · [RNA stages](results/rna_stages.csv)

## What makes the effect hard to see?

- **Supply and pairing.** A ten-minute mean wait affects a small subset of long-lived chains. Under a loading block, existing ribosomes finish about 64 QTRT1 or 68 QTRT2 chains. QTRT1 becomes the scarcer partner after about 7.2 h. Changing the interruption from 2 to 32 h leaves the QTRT1 folding shift near ten to twelve minutes. [Durations](results/durations.csv)
- **Observation window.** After restoring QTRT1 loading, TGT falls for another 4.57 h with folding. Its half-response at 13.12 h precedes closure of half its starting deficit at 31.17 h. A passive [cohort reconstruction](cohorts.py) estimates only 29% of TGT at half-response contains a QTRT1 chain completed since restoration. At eight hours only 7.9% of retained Asn marks come from such complexes. Saturation hides later replacement. [Cohorts](results/ages.png) · [Dose timing](results/dose_lags.csv)
- **External evidence.** [Whole-chain turnover](proteins/) and [isotope labeling](spot/) support an hours-long replacement scale. [Size fractionation](assembly/) is sensitive to the mass cutoff and measures a proxy for assembly. [Growing cell coverage](assembly/growing.md) is too sparse. Neither [RNA timing](transfer/) nor [compartment studies](compartments/) provided reliable gene-specific scores under the frozen rules. No measured intracellular folding time was identified.

## Numerical limits

All 42 [restoration boundaries](results/boundaries.csv) retain every state coordinate apart from the 20 pmol bath addition. [Feed and stock checks](results/mapping_feed.csv) also cover restricted access and knockout cases. QTRT2 delivery equals completion in the recorded balances. The largest chain partition residual was below 6 × 10⁻¹⁷ U.

[Pulse](results/control_balances.csv) and resumed arms had no negative free pools. During long continued holds the smallest [signed free QTRT2](results/recovery_balances.csv) was −5.97 × 10⁻¹¹ U, shrinking to −8.35 × 10⁻¹² U on refinement. The wider duration sweep reached −1.22 × 10⁻¹⁰ U, less than 0.00007 chain in magnitude. Trace immature undershoots also occur near exhaustion. Signed balances remain visible before rate clipping.

[Refinement](results/refinement.csv) tightens relative tolerance from 2 × 10⁻⁷ to 2 × 10⁻⁸ and doubles sampling density. A cumulative oxygen counter retains its 2 × 10⁻¹⁰ pmol absolute tolerance during recovery to avoid solver failure near roundoff. Across the [BDF and LSODA comparison](results/solver_comparison.csv), maximum differences were 2.02 × 10⁻⁷ in Asn fraction and 2.61 × 10⁻⁹ U in TGT. Tiny growth score differences are unresolved.
