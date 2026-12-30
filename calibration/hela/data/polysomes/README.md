# HeLa polysome comparisons

## Tuorto and colleagues

[Tuorto et al., Queuosine-modified tRNAs confer nutritional control of protein translation, EMBO Journal, 2018](https://doi.org/10.15252/embj.201899777) reports HeLa polysome profiles in Figure 4C. The caption describes standard medium (S) and serum-free medium (SF), with queuine (q) supplementation. The inset quantifies the fraction of polysomal ribosomes, with n = 5 and a t-test. The caption does not specify the dispersion statistic for panel C. The Methods define the fraction as the area under the polysomal portion of the absorbance curve divided by the area under the entire curve.

The matched SF versus SF+q comparison isolates the stated q supplementation within serum-free medium. Comparisons involving S versus SF also change serum and potentially other nutrients, proliferation and initiation. The polysomal area fraction is an occupancy proxy. It depends on initiation, elongation, ribosome distribution and the treatment of monosomes and free subunits. It does not directly measure amino acids incorporated per cell per second. The representative profiles and group summary are distinct observables.

Source PDF is [available through PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC6138434/pdf/). The digitized response is provided below.

Figure 2A's culture description gives SF for 45 days, SF+q with 20 nM queuine for 45 days, and SF+qR with 30 days SF followed by 15 days at 20 nM queuine. S and S+q are standard-medium controls, with 20 nM added q for S+q. The Figure 4C inset shows S, SF and SF+q. The Figure 4D growth plot also shows SF+qR. The article does not specify a fixed elapsed time per passage or establish equal passage durations across conditions. Its horizontal axis is passage number, and its vertical axis is cumulative population doublings. A per-passage slope cannot establish an hourly growth rate without passage timing and split information.

## Digitization

`figure4c.csv` contains the published inset bar heights and upper error-cap extents. The plotted 0–60 axis is interpreted as percent, consistent with the fraction definition. The inset does not specify its dispersion statistic. The nearby SD label applies to panel D, not demonstrably to C. The upper cap is not a measurement of SD. For the matched comparison, SF+q/SF is approximately 1.117. This ratio measures polysomal area fraction and cannot be equated with a rate ratio without a model of initiation and elongation.

`figure4d.csv` contains the plotted SF-family line centers, rounded to 0.1 population doublings. The caption describes three biological replicates and SD bars, which were not digitized. SF and SF+q are extracted from the vector line segments. The SF+qR line is partially covered by the other traces, so passages 1–5 are left blank. Later points are estimates from visible polygon fragments, using linear fits in adjacent segments and averaging at shared endpoints. They carry greater uncertainty than the complete traces. Values are graphical estimates, not raw replicate data.

Run `python3 -B extract_tuorto.py --fetch` or supply `--pdf FILE` for the exact open article PDF. Poppler's `pdftocairo` is required. The script checks the SHA-256 of the source PDF and reads the page-5 vector geometry in PDF points. It uses axis anchors and the source-specific path colors and geometry. Vector coordinates permit precise placement of the published graphical marks, but the source cannot establish underlying measurement precision. Use approximately 0.1 percentage point for the inset bar heights and 0.1–0.3 doublings for line centers, with additional uncertainty for the fitted rescue fragments. No replicate values can be recovered from these summaries.

The digitized source is [the PMC article PDF](https://rcastoragev2.blob.core.windows.net/ddbedbf497b8e91cd9774916c92f5d15/PMC6138434.pdf), SHA-256 `7ee3a55e7a41d1620f9d2d059f99b751e3ac19f9ad7200a692ba4b9eecfeaacb`. The Figure 4D extraction is exploratory and follows the Figure 4C comparison.
