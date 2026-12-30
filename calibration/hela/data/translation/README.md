# HeLa translation measurements

## Paired protein and ribosomal subunit measurements

Seedhom et al., *eLife*, [doi:10.7554/eLife.89015](https://doi.org/10.7554/eLife.89015), Fig. 6C/F and [source data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10957176.1/elife-89015-fig6-data1.xlsx). The workbook SHA-256 is `280b0dc8beb9ab225eaedcc9bb782b8366c9bc0c468c9fd398fbfabe26d4eaf8`.

Rows 86–88 are the three paired HeLa entries with protein and 18S/28S measurements. They share a date in the source and should not be assumed independent biological replicates. Protein was measured by tryptophan fluorescence of denatured lysates. The authors estimate rRNA copies from Bioanalyzer RNA peak areas, with a spike-in to correct extraction yield. The 28S count proxies 60S subunits and the 18S count proxies 40S subunits. A 60S count is an upper bound on the number of assembled translating ribosomes. It does not measure the active fraction. Paired values are 496.4, 471.2 and 487.5 pg protein per cell and 6.880, 6.272 and 5.531 million 28S copies per cell. The source's HeLa cells are larger than a 0.94 pL scenario, so transfer to a different volume or growth condition is uncertain.

The CSV also gives a **capacity scenario**, calculated as 28S copies × 6 aa/s. The source uses 6 aa/s for a hypothetical full-engagement proteome duplication calculation. It is an assumed speed and the active fraction is unknown. Conversion to pg/cell/h assumes 110 Da per incorporated residue and 6.02214076e23 molecules/mol. Mean capacity is approximately 37.4 million residues/cell/s or 24.6 pg/cell/h. This is not a measured bulk incorporation rate. A model rate can be divided by this scenario to estimate the active fraction required under the stated assumptions.

## Transit measurement

The same paper's Fig. 2B and [source data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10957176.1/elife-89015-fig2-data1.xlsx), SHA-256 `78fff897a6ae15135f717b2bf51051d0c6b422adb8fcee8b6af03026bb6fd4fa`, report HeLa ribosome runoff measured by ribopuromycylation after initiation blockade. The paper reports 70–150 s half-time to decay across measurements. The CSV contains the representative Fig. 2B signal time series, including the elongation-blocked control. The signal half-time is not a direct mean peptide transit time or an absolute bulk flux. The authors use an average protein length of 472 aa in their capacity calculation.

[Nielsen and McConkey (1980)](https://doi.org/10.1002/jcp.1041040302) measured 2.24 min transit time in high-density suspension HeLa after 24 h in fresh medium and serum, versus 1.26 min after 2 h of stimulation. The stimulated bulk synthesis rate was approximately 1.8 times control. These are condition-dependent transit and relative synthesis measurements, with elongation and termination combined.

## Direct incorporation readout and limitations

[Prostko et al. (1995)](https://doi.org/10.1074/jbc.270.11.6211), Table I, reports 661 ± 112 pmol leucine per 10⁸ HeLa cells over 15 min for the no-interferon, no-agent condition, after resuspension in defined serum-free medium. The authors give the mean and range of triplicate samples. Taken literally, the printed units correspond to 4.42e3 leucine molecules/cell/s. This is strikingly low relative to the ribosome-capacity scale. The reported units, precursor specific activity and different conditions do not establish a reliable absolute bulk residue flux for normally growing HeLa. Retain the source readout as reported, and avoid calibrating total synthesis to it without resolving the discrepancy. A conversion to total residues would also require the leucine fraction and intracellular precursor specific activity.

## Reproduction

Run `python3 -B extract_translation.py --source-dir SOURCE_DIRECTORY --out OUTPUT_DIRECTORY` with openpyxl installed. Download the two source workbooks above into the source directory. The extraction preserves the paired source rows and the representative runoff time series.
