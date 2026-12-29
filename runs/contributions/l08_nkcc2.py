"""Optional human thick ascending limb episode, Q13621 RHEA:72395.
Use the TAL topology in CJASN 9:1974–1986 (2014), Fig 1, including
apical K recycling. A finite tubular aliquot differs from the existing
serosal bath for Na/K ATPase and KCC4. Compare entry minus reversal
and pump turnover with equal initial tubular ions and varying ROMK.

Assume equal effective volumes as for NKCC1. Tubular changes from
this pair are -J Na, -2J chloride, and -J + ROMK efflux K. Shared
cytosol receives the opposite increments. No transepithelial voltage
or paracellular flux prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_nkcc1 import ChlorideLoading
from runs.contributions.l10_nak import potassium_in, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PotassiumReturn(Component):
    source = (
        "Short interval of outward K drive. Assume open ROMK tetramers "
        "return 0.2 U/T per U at unit intracellular K, comparable to "
        "NKCC2 demand. Ignore gating changes over the pulse."
    )
    channel: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    tubular: Stock = reads_amount(U)
    efflux = parameter(0.2 / (U * T), nonnegative=True)
    recycle = flow(source=internal, target=tubular, rate=efflux * channel * internal,
                   publish_total=True)


nkcc2, romk, na, k, cl = (
    cell.stock(cytosol, name, U) for name in (
        "apical_nkcc2", "open_apical_romk", "tal_lumen_na", "tal_lumen_k", "tal_lumen_cl",
    )
)
# Borrow the symmetric fully loaded NKCC1 law, without isoform-specific calibration.
route = ChlorideLoading(active=nkcc2, no=na, ni=sodium_in, ko=k, ki=potassium_in,
                        co=cl, ci=chloride_in).named("nkcc2")
parts: tuple[Component, ...] = (
    route, PotassiumReturn(channel=romk, internal=potassium_in, tubular=k),
    *(synthesis(p, 0 * U / T, source="Optional active surface pulse.") for p in (nkcc2, romk)),
    *(degradation(p, 0.1 / T, source="Borrow NKCC1 surface residence.") for p in (nkcc2, romk)),
)
start: dict[Stock, Quantity] = {nkcc2: 0 * U, romk: 0 * U, na: 3 * U, k: 0.5 * U, cl: 3.5 * U}
