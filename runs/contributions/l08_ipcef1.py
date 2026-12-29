"""Q8WWN9. IPCEF1 rides on cytohesin-2 and raises its ARF6 loading.

Physical interaction, PMID 12920129 (two-hybrid, pull-down and
mammalian cells): the IPCEF1 carboxy-terminal 121 residues bind the
cytohesin-2 coiled coil. The two sit together in the cytosol and
IPCEF1 reaches the plasma membrane after EGF only through that
contact. Demonstrated change in activity, same paper: IPCEF1 raises
cytohesin-2 stimulated ARF-GTP formation in vitro and in cells,
without a fold value in the abstract. PMID 22085542 (MDCK, CaCo-2):
the CNK3-IPCEF1 fusion is needed for HGF-dependent Arf6 activation.
The peroxidase term (GO:0004601, ISS) has no experiment behind it
and is not modeled.

One IPCEF1 binds one free CYTH2 from l11_cyth2. The pair takes one
surface PIP3 through the cytohesin PH domain, the assumed form of
the growth-factor cue, and there turns mobile ARF6-GDP into surface
ARF6-GTP with one free GTP in and one GDP out. ARF6-GTP feeds ARAP2
reset, surface ARNO docking and the other ARF6 readers. Paired CYTH2
is withheld from Golgi ARF1, the surface ARF1 route and neurite
transport. Compare those across IPCEF1 supply at fixed CYTH2, PIP3
and ARF6-GDP.

Count IPCEF1 in free, paired and surface states, CYTH2 in all three
of its pools here plus its own, and one PIP3 in the surface state.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cyth2 import free as cyth2, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytohesinPartner(Component):
    source = (
        "PMID 12920129. Assumed: 1:1 pairing at 1/(U T) with 2 T "
        "residence, and the l01_cyth1 lipid recruitment, 1 T capture "
        "at unit PIP3 and 2 T residence, one lipid per recruited "
        "pair. Borrowed: the 1/(U² T) cytohesin exchange of "
        "l01_cyth2_neurite as the unassisted rate. Assumed: gain 2 "
        "for the paired form, a placeholder for the unreported "
        "increase. No unpaired surface CYTH2 route to ARF6 is added, "
        "so the gain is read against that borrowed scale."
    )
    partner: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    join = cycle(rate=binding * partner * gef,
                 per_cycle=[spend(1, partner), spend(1, gef), form(1, pair)])
    split = cycle(rate=off * pair,
                  per_cycle=[spend(1, pair), form(1, partner), form(1, gef)])
    recruit = cycle(rate=capture * pair * lipid,
                    per_cycle=[move(1, pair, local), spend(1, lipid)])
    leave = cycle(rate=escape * local, per_cycle=[move(1, local, pair), form(1, lipid)])
    load = cycle(rate=gain * exchange * local * resting * donor,
                 per_cycle=[move(1, resting, loaded), move(1, donor, displaced)],
                 publish_extent=True)


free, pair, local = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_ipcef1", "cytosolic_cyth2_ipcef1", "surface_pip3_cyth2_ipcef1"))
parts: tuple[Component, ...] = (
    CytohesinPartner(partner=free, gef=cyth2, pair=pair, lipid=pip3, local=local,
                     resting=mobile, loaded=active, donor=gtp, displaced=gdp).named(
                         "l08b_ipcef1_cyth2_arf6"),
    # Pairing and loss draw on free IPCEF1. Free CYTH2 and PIP3 keep
    # their policies in l11_cyth2 and l10_inpp5k.
    Access(pool=free).named("l08b_ipcef1_free_access"),
    synthesis(free, 0 * U / T, source="Optional IPCEF1 supply, no message modeled."),
    degradation(free, 0.1 / T, source="Borrow the CYTH2 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
