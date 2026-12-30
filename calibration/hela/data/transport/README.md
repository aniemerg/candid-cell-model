# HeLa q and Q availability

Source is [Burtnyak et al., PNAS 2025](https://doi.org/10.1073/pnas.2425364122), [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12207525/). The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12207525.1/pnas.2425364122.sapp.pdf) contains Fig. S9 and the supplemental methods on pp. 2–4. The [main Fig. 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12207525.1/pnas.2425364122fig04.jpg) supplies the printed kinetic parameters and APB percentages. Work concerns ordinary HeLa micronutrient salvage and remains independent of the neighboring covert-human-cell project.

## S9, 48-hour free-base exposure

`s9_lcms.csv` contains approximate readings of the colored markers in panels B (WT) and C (SLC35F2 knockout). The dose is the initially added free queuine (q), in nM. Q denotes the nucleoside queuosine and Q5MP the nucleotide. The y axes are logarithmic and labeled pmol. Preserve the plotted pmol as reported, with no per-cell conversion. The caption calls these concentrations, but the axis unit is an amount. The source reports no quantitative points for unmarked species and doses. Absence is unknown or below detection, and does not establish zero.

The methods describe 6-well cultures in 2 mL OptiPro serum-free medium. For medium, 100 µL was extracted and the measured amount multiplied by 20 to account for 2 mL. Cytosol extracts came from the washed well and were reconstituted in 100 µL. There is no matched final cell count or cytosolic volume in the figure or methods. These details leave a normalization ambiguity. In the KO media, 5, 10, 25, 100 and 250 nM input corresponds nominally to 10, 20, 50, 200 and 500 pmol in 2 mL, whereas the plot reads about 4.2, 7.9, 23, 98 and 267 pmol. These happen to be near the nominal amount in 1 mL. The published methods do not resolve whether the difference reflects a plotting convention, recovery, exposure or another cause. Do not silently rescale the plot, assume a recovery factor, or infer flux by mass balance. Cytosolic pmol also cannot be converted to µM without a matched volume and cell count.

At 25, 100 and 250 nM q, WT cytosol reads roughly 0.41, 5.8 and 5.8 pmol, and WT medium q about 1.4, 67 and 207 pmol. The corresponding KO cytosol reads about 0.040, 0.096 and 0.44 pmol, with media q about 23, 98 and 267 pmol. WT medium Q is visible at 100 and 250 nM. This supports a major contribution of SLC35F2 to q availability, with residual q uptake or accumulation in the KO. It does not identify the residual carrier or a q efflux rate. Culture growth, uptake, tRNA incorporation and turnover, salvage and export all contribute to these endpoints.

`extract_s9.py` uses Poppler `pdfimages` to read only page 12 of the supplement, then composites the native 1199 × 1027 image with its mask. Hand-located markers are refined by averaging saturated color pixels in a 5 × 5 window. The panel axes convert pixel y linearly to log10(pmol) from 0.01 to 1000, with separate panel coordinates. The marker x position is checked against the log-dose axis. The overlay shows the extracted centers in green. A 2–3 pixel placement uncertainty corresponds to roughly 0.055–0.082 log10 units, or about 14–21% multiplicatively. This is a digitization allowance, not a measurement error. The paper does not provide replicate uncertainty for these points. The figure may include error bars at some markers, which are not transcribed.

## S9A, approximate APB band ratios

Only WT was shown in S9A. `s9_apb.csv` estimates Q/(G+Q) separately for Asn and His using background-subtracted grayscale band intensity. The source does not print percentages. `extract_s9_apb.py` locates each lane and its two bands, interpolates a local background between two strips, and integrates the intensity deficit within each rectangle. Negative signed signals are clipped to zero for the ratio only. The overlay marks Q in green and G in blue. The sensitivity columns vary band half-height from 4 to 8 native pixels and background by ±3 grayscale levels. They do not cover all systematic errors. The processed image may be saturated or nonlinear and lane curvature and background can bias the results. In particular 0 and 1 are estimator boundaries, not proof of absent or complete modification. Use these values as illustrative checks, not precise calibration targets. The authors describe 25 nM as sufficient for full modification in this 48-hour experiment.

To reproduce the two extractions, supply the supplement PDF above and an output directory.

```sh
python3 extract_s9.py /path/to/pnas.2425364122.sapp.pdf /path/to/output
python3 extract_s9_apb.py /path/to/pnas.2425364122.sapp.pdf /path/to/output
```

The scripts require Pillow and Poppler. The supplement SHA-256 used here is `ddaa0578871356a2a42c5c0fd69728ea99c27e39a7face179204cece6d04ad1657`.

## Fig. 4, distinct assays

`fig4_apb.csv` transcribes the percentages printed in panels D and E as fractions. The methods describe the APB assay after 24 h. The plotted labels give 25 nM added form in WT and 250 nM in the SLC35F2 KO, with 25 µM competitor where indicated. The caption describes 25 nM generally, so the panel-specific labels take precedence. The unblocked q fractions are 0.63 and 0.60, respectively. With YM155 they are 0 and 0.51. For Q the corresponding values are 0.63 and 0.03 without competitor, and 0 and 0 with YM155. These are different doses and genotypes, so the fractions cannot directly estimate a same-dose transport ratio. The q and Q experiments distinguish inhibition in WT from residual modification in KO. Other tested competitors are included as printed.

`fig4_kinetics.csv` transcribes apparent parameters from the reciprocal plots. Q uptake in QNG1-KO cells uses intracellular Q plus Q5MP. q uptake in QTRT1-KO cells avoids exchange into tRNA. Panel B includes both q uptake routes. Panel C uses saturating YM155 to inhibit SLC35F2, leaving the unidentified route. The reported Km values are apparent dose scales and Vmax values are preparation-level pmol/min. The source does not supply a matched cell count for converting these rates to per-cell or cytosolic µM/h. The fitted combined Km in B is not an isolated SLC35F2 binding constant. The inhibited C fit must not be added to B as a second independent route. Transport capacity depends on membrane-localized transporter abundance, which these measurements do not establish.

A replaceable early-pulse approximation can use a saturating q import law with the 67.3 nM apparent scale, and a separately sized Q import law with 174 nM. The same SLC35F2 stock can support both forms. An additional q route is supported by the inhibited experiment, with a 259 nM apparent scale, but its identity and abundance are unknown. Do not add its contribution twice. A fixed external concentration approximates a buffered reservoir and cannot explain the measured late medium depletion. A longer model needs extracellular amount, cell growth, and an explicitly assumed export or recycling process. The mechanism and regulation of q export remain unresolved.


## S10, 48-hour nucleoside exposure

The numerical S10 amounts and gel were extracted after the initial
forecast at cc9ba5450 and a second forecast at 99741033e using Hung 4I.
Qualitative statements about S10 were already known. This is an
exploratory transfer between experiments with different cell preparations.

Run `python3 -B extract_s10.py supplement.pdf output` with the same
supplement. Fig S10 is on PDF page 13. The plotted headings identify
WT as B and SLC35F2 knockout as C. Panel letters in the last sentence of
the caption are inconsistent with the headings. The LC-MS method is
the same as for S9. A separate calibration of the five log decades in
each panel and the x-axis dose calibration use the 1199 × 1030 native
image. Pixels with the expected marker color are averaged within ±2
pixels. Markers within seven vertical pixels of another measured form
are flagged. Three vertical pixels correspond to about 21% on the amount
axis. Unmarked doses and analytes are unknown. No error model is inferred
from the symbols or lines.

WT Panel A has nine lanes in the same order as S9. The primary apparent
fraction uses the integrated upper band divided by the two main bands,
after subtracting local background. The range varies the same offsets
and window sizes as S9. A faint extra stripe lies between the His bands.
Its identity is unknown. The column stripe_as_G shows an alternative
that assigns the entire stripe to unmodified molecules. Apparent plateau
occupancy for His changes by about ten points under that assumption.
The input PNG is a processed figure. Saturation and nonlinearity are
additional uncertainties not covered by that range.
