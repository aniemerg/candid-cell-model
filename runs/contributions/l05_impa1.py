"""P29218 GO:0008934 and GO:0000287. IUPHAR Guide to Pharmacology
target 1464 lists both 1- and 4-phosphate substrates. Use existing
BPNT1-derived inositol 4-phosphate and Mg-loaded IMPA1 dimers.
Human CDIPT O14735 supplies the forward reaction, assuming a finite
ER CDP-DAG pulse and negligible reverse transfer. Keep mitochondrial
CDP-DAG separate. Assume successive 1 T times at unit inputs to
resolve substrate transfer on the shared timescale. Inositol moves
once through each pool. Water and proton balance are implicit."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l12_bpnt1 import ip
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l01_pitpna import er_pi


class InositolRecycling(Component):
    source = __doc__
    impa1: Stock = reads_amount(U)
    cdipt: Stock = reads_amount(U)
    inositol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ip: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=hydrolysis * impa1 * ip,
        per_cycle=[spend(1, ip), form(1, inositol), form(1, phosphate)], publish_extent=True,
    )
    synthesize_pi = cycle(
        rate=transfer * cdipt * inositol * donor,
        per_cycle=[spend(1, inositol), spend(1, donor), form(1, lipid), form(1, cmp)],
        publish_extent=True,
    )


impa1 = cell.stock(cytosol, "active_impa1_dimer", U)
cdipt = cell.stock(cytosol, "er_cdipt", U)
inositol = cell.stock(cytosol, "myo_inositol", U)
donor = cell.stock(cytosol, "er_cdp_dag", U)
reaction = InositolRecycling(
    impa1=impa1,
    cdipt=cdipt,
    inositol=inositol,
    donor=donor,
    ip=ip,
    phosphate=phosphate_c,
    cmp=cmp_c,
    lipid=er_pi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (impa1, cdipt,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    impa1: 1 * U,
    cdipt: 1 * U,
    inositol: 0 * U,
    donor: 1 * U,
}
