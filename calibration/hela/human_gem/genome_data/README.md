# The complete Human-GEM input

[Human-GEM.mat](Human-GEM.mat) is an unmodified copy of [Human-GEM v2.2.0, revision 142eb12](https://github.com/SysBioChalmers/Human-GEM/blob/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.mat). The Human-GEM authors and contributors release this work under [CC BY 4.0](LICENSE.md). The underlying reconstruction is described by [Robinson et al., 2020](https://doi.org/10.1126/scisignal.aaz1482). Cite the [source release](https://github.com/SysBioChalmers/Human-GEM/releases/tag/v2.2.0) when reusing the matrix, derived catalogue or flux tables. The HeLa allocation, bounds, projections and simulations here are local modifications. The upstream authors have not endorsed them.

The runtime verifies SHA-256 `168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d` before loading the 8,349 compartment-specific metabolite rows, 12,677 native reaction columns, 53,961 nonzero entries and 2,859 genes. It preserves source order, direction, IDs and rule strings. The included file is sufficient for offline use. [The source reader](../../../../runs/hela_gem/genome_source.py) creates separate nonnegative directions and complex choices and a sparse mapping back to the original columns. The release contains 1,652 exchange or demand reactions and 7,512 reactions with gene rules.

## Data used for HeLa

- [Gene crosswalk](genes/README.md) links active catalytic sites to protein cohorts through pinned protein identifiers. Shared kinetic families use their existing common budget. Unavailable assignments remain explicit.
- [Turnover numbers](turnover/README.md) transfer enzyme constraints from ecHumanGEM when reaction, direction and catalyst agree. [Glycan kinetics](turnover/glycan_rates.md) and [hexosamine assays](hexosamine/README.md) describe exceptions and sensitivity cases. The source matrix remains intact.
- [Glycosylation sites](glycans/README.md) set demand for core transfer to newly synthesized chains. We distinguish detected sites from site occupancy.
- [Medium](medium/README.md), [sterols and lipids](sterols/README.md) and [albumin](albumin/README.md) distinguish formulated concentrations, serum proxies and measured cellular ratios. Extracellular totals follow the actual bath and cell population.
- [Cofactor measurements](cofactors/README.md) constrain expansion of the intracellular coenzyme inventory. The existing host retains the pyridine pair used in its redox equation.

## From the release to a culture

Each full calculation keeps the source rows and columns. The culture defines which exchanges can supply material. Only solvent, acid buffering and the stated external gas boundaries behave as reservoirs. Unsupported inward exchange, generic biomass, the already-owned core reactions and internal reactions with unbalanced formal charge are restricted. Two examples of charge defects, `MAR03167` and `MAR03265`, could otherwise drain electrons without a coupled acceptor. The source-bound diagnostic can reproduce the effect of admitting these reactions.

Three gene rules have additional direction-independent restrictions in the working allocation. [DPM1, DPM2 and DPM3](https://pmc.ncbi.nlm.nih.gov/articles/PMC212771/) make the donor at `MAR07271`, [ALG9](https://pubmed.ncbi.nlm.nih.gov/15148656/) acts at `MAR07275` and [ALG12](https://pmc.ncbi.nlm.nih.gov/articles/PMC11846398/) at `MAR07276`. The released alternatives can be enabled with `--release-glycan-rules`.

[The kinetic projection](../network.json) is generated separately from the same file. Its reactions express finite carrier and enzyme kinetics, charging, precursor formation, energy conversion and previously assigned host operations. The full allocation uses these catalysts' remaining capacities. The reaction tables count the gross operations of both layers and report the full allocation's contribution separately. An inactive column may be unavailable in this medium, unnecessary for the chosen demands, bypassed by another optimum or blocked by the reconstruction. None of these observations establishes absent biology in a cell.
