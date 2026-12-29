"""UPB-O95876-Q9ULD6. Assemble CPLANE from WDPCP, INTU and FUZ.

PMID 35427153 (Langousis et al. 2022, Sci Adv 8:eabn0832; purified
mammalian proteins, near-atomic structures of human WDPCP-INTU-FUZ
and of the mouse complex with Rsg1): the three proteins form one
defined complex that binds phospholipids, including PI3P, through
several modules. l12_cplane tracks that complex as a preassembled
1:1:1 unit with no subunit supply.

Free INTU and FUZ form a pair, and free WDPCP completes the mobile
CPLANE unit of l12_cplane. Supplying chains instead of complexes
makes the scarcer of WDPCP, INTU and FUZ limit mobile CPLANE, and
through it basal positioning, peripheral IFT-A recruitment, and the
CCDC15, CCDC78 and TMEM67 routes that draw on the same unit. All
three chains start at zero, so nothing changes until they are added.
Preassembled supply in l12_cplane still works and adds to this.

Assumed: assembly order. INTU with FUZ first is chosen because the
complex is stable as a trimer and no free WDPCP subcomplex is
described in the abstract. Which subunit pairs touch directly is not
taken from it, so the order is a bookkeeping choice and not a claim
of direct WDPCP:INTU binding. Both steps are irreversible over the
pulse, with no chain turnover, Rsg1 or lipid dependence. Each pair
holds one INTU and one FUZ, and each complex one of all three.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbs5 import BbsAddition
from runs.contributions.l12_cplane import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CplaneAssembly(BbsAddition):
    source = (
        "PMID 35427153, one defined 1:1:1 complex. Rate assumed: the "
        "irreversible 1/(U T) assembly scale at unit partners that "
        "l01_bbs5 uses for stable coat additions."
    )


wdpcp, intu, fuz, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_wdpcp", "free_intu", "free_fuz", "intu_fuz",
))
parts: tuple[Component, ...] = (
    CplaneAssembly(precursor=intu, incoming=fuz, product=pair).named("l01b_wdpcp_intu_pair_join"),
    CplaneAssembly(precursor=pair, incoming=wdpcp,
                   product=mobile).named("l01b_wdpcp_intu_complex_join"),
)
# Replace mobile CPLANE supply with chains. Compare basal CPLANE and
# peripheral IFT-A as WDPCP or INTU is lowered at fixed partners.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
