"""R-HSA-196929, FLAD1 makes FAD from FMN. This cell took riboflavin in
and phosphorylated it to FMN (l08_riboflavin), and there the chain
stopped: nothing consumed cytosolic FMN, while cytosolic FAD existed
only as the thing SLC25A32 carries into the matrix (l03_slc25a32) with
no source of its own. FLAD1 is the missing step between them.

Enzyme and molecular form: cytosolic FAD synthase transferring the
adenylyl group of ATP onto FMN, releasing pyrophosphate. Reactome calls
the reaction a phosphorylation; the chemistry is adenylyl transfer, and
that is what is written here. What distinguishes the changed form
downstream: FMN is the cofactor of the peroxisomal hydroxyacid oxidases
(l06_hao1, l12_hao2) and goes no further, while FAD is what SLC25A32
imports into the matrix, where it loads ACAD8, GCDH and ETFDH for
beta-oxidation and the electron transfer flavoprotein route. So this
step decides how much of the riboflavin taken up reaches mitochondrial
flavoenzymes rather than staying as FMN.

The bifunctional molybdopterin adenylyltransferase domain of FLAD1 and
the FAD-hydrolysing activity reported for it are left out, not set to
zero; so is the nuclear isoform.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_slc25a32 import outside as fad
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_riboflavin import fmn
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FadSynthesis(Component):
    source = (
        "R-HSA-196929 with FLAD1 as catalyst and PMID 16643857 as its "
        "reference, human FAD synthetase characterised on recombinant "
        "protein, as recalled and not re-read here: micromolar FMN and "
        "ATP affinities, with magnesium required. No kcat is taken "
        "from it. Borrowed: the dilute 1/(U U T) coefficient of the "
        "riboflavin kinase in l08_riboflavin, so the two steps of the "
        "same pathway share a scale. Assumed: one ATP consumed per "
        "FAD with pyrophosphate released rather than ADP, which is "
        "the chemistry of adenylyl transfer, magnesium and protons "
        "buffered, and no reverse hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[move(1, substrate, product), move(1, atp, ppi)],
        publish_extent=True,
    )


# Owned here: active FLAD1. Cytosolic FMN keeps its owner
# (l08_riboflavin), cytosolic FAD keeps l03_slc25a32, and ATP and
# pyrophosphate keep l10_exchange and l05_dtd1.
active = cell.stock(cytosol, "active_flad1", U)
parts: tuple[Component, ...] = (
    FadSynthesis(enzyme=active, substrate=fmn, product=fad, atp=atp_c,
                 ppi=ppi).named("l06_flad1_fad_synthesis"),
    synthesis(active, 0.1 * U / T, source="Assume replacement at 1 U active enzyme, as for RFK."),
    degradation(active, 0.1 / T, source="Borrow the 10 T lifetime used for RFK."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
