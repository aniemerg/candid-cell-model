"""KICS2-containing KICSTOR localizes existing GATOR1 to lysosomal Rags.

Compare KICSTOR availability across equal LAT2 message pulses at different
free leucine. In l06_gator the leucine input controls GAP activity. Here
scaffold availability controls access to Rag, without another amino acid
sensor or a second GATOR1 pool. Follow Rag-GTP and surface mTORC1 through
to the accessible cargo message. Assume rapid docking with independent
abundant sites, negligible ligand depletion and no scaffold consumption.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l06_gator import switch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalGAPAccess(Component):
    source = (
        "R03 Q96MD2 GO:0140007 IDA 621429, GO:1904262 IMP 621421–2. "
        "Wolfson et al. doi:10.1038/nature21423, cultured human cells. "
        "KICSTOR recruits GATOR1, enabling inhibition of mTORC1 on nutrient "
        "withdrawal. Assume negligible off-surface Rag encounters, half "
        "recruitment at 0.25 U scaffold and constitutive localization."
    )
    scaffold: Stock = reads_amount(U)
    gap_flux: Flow = reads_flow(U / T)
    half = parameter(0.25 * U, within=(0.001, 1000))
    localize = control(
        target=gap_flux, replace=gap_flux.baseline * scaffold / (scaffold + half),
    )


kicstor = cell.stock(cytosol, "lysosomal_kics2_kicstor", U)
access = LysosomalGAPAccess(scaffold=kicstor, gap_flux=switch.turn_off)
supply = synthesis(
    kicstor, 0.05 * U / T, source="Assume production, assembly and arrival balance loss at 1 U.",
)
loss = degradation(kicstor, 0.05 / T, source="Borrow illustrative GATOR1 turnover, lifetime 20 T.")
parts: tuple[Component, ...] = (access, supply, loss)
start: dict[Stock, Quantity] = {kicstor: 1 * U}
