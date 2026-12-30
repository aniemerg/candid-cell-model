# Glucose-fed respiratory compensation candidates

The forecast was committed as `a453bcd67`. The descriptions below were prepared before reading the controls.

## mOGT 2017

*Mitochondrial O-GlcNAc Transferase (mOGT) Regulates Mitochondrial Structure, Function, and Survival in HeLa Cells*, [DOI](https://doi.org/10.1074/jbc.M116.726752), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC5377768/), [university-hosted PDF](https://scholarwolf.unr.edu/server/api/core/bitstreams/701d47c0-92ea-4695-9554-dfc04ff3569b/content), Fig. 5, methods on extracellular flux analysis.

Use NT siRNA control. Cells were reseeded 40,000/well in quadruplicate 2 days after transfection, then grown for 24 h at 37 °C and 5% CO₂ before assay. The high-glucose culture condition was 25 mM glucose, 2 mM glutamine and 1 mM sodium pyruvate. Glycolysis stress assay involved 1 h glucose-free medium followed by 25 mM glucose, 1 µM oligomycin and 2 mM 2-deoxyglucose as printed. The last dose is unusual for this assay and should be retained as reported. Exact injection intervals and complete glucose-free assay formulation were not specified. Do not assume the culture formulation equals the assay medium.

Fig. 5B is basal glycolysis after glucose, 5C maximal ECAR after oligomycin, 5D reserve, defined as capacity minus basal. Each axis reads mpH/min/µg protein. Methods describe normalization to protein concentration in µg/mL per well, leaving a possible volume convention discrepancy. Caption describes one representative experiment from three independent experiments, mean ± SE. The plotted scatter represents wells in the representative experiment, not three independent biological experiments. These are summary statistics, not time traces.

## 6-Methoxyflavone 2025

*6-Methoxyflavone inhibits glycolytic energy metabolism in HeLa cells*, [DOI](https://doi.org/10.1186/s12885-025-14133-9), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12004806/), Fig. 7A and glycolysis stress test assay methods. Use DMSO vehicle only. Cells cultured in HyClone DMEM with 10% FBS at 37 °C and 5% CO₂. Drug/vehicle treatment duration 48 h. The paper does not specify seeding density, initial XF assay medium composition, starting volume or equilibration time in the glycolysis stress test methods.

XF24 ECAR recorded at 12 points over 100 min. Glucose, oligomycin and 2-DG were added in order. Reported injections were 56 µL of 100 mM glucose, 62 µL of 10 µM oligomycin and 69 µL of 500 mM 2-DG. With an assumed 500 µL initial volume, the resulting concentrations at injection are approximately 10.1 mM glucose, 1.00 µM oligomycin and 50.2 mM 2-DG. The assumptions are required for these concentrations. Figure annotation label positions fall near 25, 53 and 77 min, respectively, but exact injection times are not documented in methods. The plotted ECAR axis reads mpH/min. Figure caption reports five biological replicates. Authors define reserve as maximal post-oligomycin minus maximal pre-oligomycin ECAR. Glucose and capacity are separately corrected by subtracting the last pre-glucose rate.

## Interpretation

ECAR measures pH change, including respiratory CO₂ and other acids, with dependence on buffer capacity, sampling volume and assay medium. It is not a direct lactate or ATP flux. A change after oligomycin is an acute assay response under glucose refeeding and may include altered respiratory acidification. Conversion to glycolytic ATP needs a calibrated proton efflux measurement and respiratory correction, plus assumptions about lactate/pyruvate fate. Neither study provides a direct matched ATP demand measurement here. The released estimates below retain those qualifications.

## Released controls

`mogt_fig5_nt.csv` reads the NT-siRNA mean line and upper SE cap in Fig. 5B/C/D from the university PDF raster. The source plot was extracted at its embedded 1490 × 1306 resolution. Approximate mean / upper-cap pixel y positions in cropped panels B, C, D were 164/145, 357/334 and 345/324. Corresponding zero and unit-scale pixels were 524 and 160 px/unit, 553 and 96 px/unit, 564 and 160 px/unit. The published panel values do not obey the stated reserve = capacity − basal relationship. The displayed C−B is approximately −0.21 while D is approximately +1.37. Score separately and retain this discrepancy. Methods and figure normalization conventions remain as described above.

`methoxy_fig7a_vehicle.csv` reads the blue 0.16% DMSO series from the embedded figure (1233 × 2483 pixels). The panel legend and caption identify vehicle. Time positions are approximations from axis tick spacing, with about ±1 min uncertainty. The line centers were read against the ECAR axis, approximately 10 pixels per mpH/min and zero at image y≈290. Upper bar extent is the vertical distance from the line to its upper cap in mpH/min. The caption does not identify the error-bar statistic, so these are not labelled SD or SEM. The first three points overlap other traces and cannot be separated reliably, so are blank. The plot does not establish an absolute glycolytic ATP flux. The 5 biological replicates are reported by the authors. Use the plotted response to compare glucose, oligomycin and 2-DG phases, with assay buffer and normalization limitations above.

No source images are included. For reproduction, use `pdfimages -f 9 -l 9 -png mogt.pdf mogt` on the university-hosted paper and `pdfimages -f 20 -l 20 -png methoxy.pdf methoxy` on the 2025 article PDF at https://link.springer.com/content/pdf/10.1186/s12885-025-14133-9.pdf. The mOGT panel crops are B top right, C bottom left and D bottom right. The blue line in methoxy panel A is vehicle. Read marker centers and upper caps against the axis. These are visual estimates, not original numerical data.


### Hidden baseline sensitivity

Panel 5B shows four visible NT dots, 5C three and 5D four. The published means are therefore unsafe to treat as repeated paired values on identical wells. Compare 5C / 5B as reported and keep (5B + 5D) / 5B as a diagnostic of the incompatibility only.

For Methoxy, the last baseline point appears under overlapping traces. A distinct blue segment is visible between this point and the first post-glucose measurement. The supplied `vehicle_blank.py` fits a straight line to the 52 resolved columns and evaluates it at the extrapolated third sampling position. The underlying embedded image (SHA-256 ef67a01dc15bf621128998da0f2e95d66a496444ab17b8dd5874c53f7a0e82ba) is from page 20. The estimate is about 1.91 mpH/min. Its ±0.7 reading allowance includes ±0.5 for localizing the point and ±0.2 for the spacing and extrapolation. This estimate depends on straight connectors and regular x spacing. It is a sensitivity to an unreadable blank. The primary test therefore remains incompletely observed. The uncorrected peaks provide a direct comparison. The 2-DG phase is not a replacement for the pre-glucose blank.
