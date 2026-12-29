"""TNNT2 capture by tropomyosin before troponin completion.

PMID 7961927 measured cardiac TnT binding to tropomyosin (association
constants across preparations 0.2–0.6 per micromolar at 300 mM KCl).
PMID 10850966 supports regulation by intact wild-type human cardiac
troponin in reconstituted thin filaments. Assume a tropomyosin-first
route competing with free trimer formation. Use low regulatory calcium
at incorporation. No ATPase regulation assigned to isolated TnT.

Compare blocked unit supply, ALPK2 marking and subsequent myosin
ATP use as C-I pairs vary. Each contact holds one TNNT2 and one
tropomyosin dimer. Each completed unit also retains one C-I pair and
seven preexisting ACTC1 subunits, as on the original decoration route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_actc1 import mature, tropomyosin, blocked
from runs.contributions.l01_tnni3 import t, pair
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TnTAnchor(TransContact):
    source = (
        "Borrow C-I capture 1/(U T) and 2 T residence. Do not "
        "transfer high-salt equilibrium constants to cytosolic U."
    )


class AnchorCompletion(Component):
    source = "Assume stable decoration in 1 T at one matched set of inputs."
    anchor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    decorate = cycle(rate=assembly * anchor * pair * polymer / 7,
                     per_cycle=[move(1, anchor, unit), spend(1, pair), spend(7, polymer)],
                     publish_extent=True)


anchor = cell.stock(cytosol, "tnnt2_cardiac_tropomyosin", U)
parts: tuple[Component, ...] = (
    TnTAnchor(receptor=t, sites=tropomyosin, occupied=anchor),
    Access(pool=t).named("tnnt2_anchor_access"),
    Access(pool=anchor).named("tnnt2_tpm_access"),
    AnchorCompletion(anchor=anchor, pair=pair, polymer=mature, unit=blocked),
)
start: dict[Stock, Quantity] = {anchor: 0 * U}
