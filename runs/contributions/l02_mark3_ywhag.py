"""UPB-P27448-P61981. 14-3-3 keeps MARK3 in the cytoplasm rather
than on the plasma membrane.

PMID 16959763 (TAP of 14-3-3 zeta from transgenic mouse tissue)
lists MARK3 among 14-3-3 partners. PMID 16968750 (human cell lines)
gives the consequence: 14-3-3 binds multiply phosphorylated MARK3
through its phosphate pocket; wild-type MARK3 is in both cytoplasm
and plasma membrane, a 17-site alanine mutant that cannot bind
14-3-3 is strikingly at the plasma membrane through its C-terminal
KA-1 domain, and losing 14-3-3 does not change catalytic activity.

Coded here: active cytoplasmic MARK3 of l05_mark3_mitf attaches to
the plasma membrane and returns. The attachment hazard falls with
available 14-3-3, read as the YWHAG dimer of l05_mitf_ywha plus the
YWHAZ family proxy of l04_foxo3 that the other MARK3 routes use.
Cytoplasmic MARK3 stays one pool whether or not 14-3-3 is on it,
because activity is unchanged; the membrane pool is absent from the
cytoplasmic MITF, CDC25C and tau routes. So when other clients hold
14-3-3 (MITF, PRAS40, AS160, TBC1D1, FOXO3), more MARK3 leaves for
the membrane and those marks fall.

Not counted: the 14-3-3 dimer a bound MARK3 occupies, so 14-3-3 is
slightly over-available to other clients. Hepatocyte YWHAG is 4.6e5
copies per cell (PMID 35579278, EV2 Tab3 row 4865), large next to a
kinase, but that total sets no U here. Phosphorylation of the 17
sites is taken as given. Membrane substrates of MARK3 are not
assigned, and membrane MARK3 is not degraded here. Its lifetime
there is unknown, not infinite. Nothing happens without MARK3.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_mark3_mitf import enzyme
from runs.contributions.l05_mitf_ywha import gamma
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembranePartition(Component):
    source = (
        "PMID 16968750. Assume 1/T attachment without 14-3-3, half "
        "of that at 1 U of 14-3-3 dimers, and a 2 T membrane "
        "residence. All three assumed; only the direction and the "
        "unchanged activity are measured."
    )
    cytoplasmic: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    attach = parameter(1 / T, nonnegative=True)
    detach = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    leave = flow(source=cytoplasmic, target=membrane,
                 rate=attach * cytoplasmic * half / (half + first + second),
                 publish_total=True)
    back = flow(source=membrane, target=cytoplasmic, rate=detach * membrane)


membrane = cell.stock(cytosol, "plasma_membrane_mark3", U)
parts: tuple[Component, ...] = (
    MembranePartition(cytoplasmic=enzyme, membrane=membrane, first=gamma,
                      second=ywhaz).named("l02_mark3_membrane_partition"),
)
# Count MARK3 across active_mark3 and plasma_membrane_mark3.
start: dict[Stock, Quantity] = {membrane: 0 * U}
