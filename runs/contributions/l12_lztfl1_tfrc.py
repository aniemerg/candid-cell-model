"""Q9NQ48, PMID 31895934. LZTFL1 associates with AP-1 and
AP-2 and supports TFRC surface presentation and recycling. Select
an AP-1A-dependent branch at the recycling compartment. This site
of action and competition for the cytosolic BBSome regulator are
hypotheses. Compare available LZTFL1 for newly assembled BBSome
and TFRC return under matched apo cargo with varying AP-1A.
Each occupied adaptor holds one LZTFL1. Loaded also retains one
receptor and one apo-transferrin until surface release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_lztfl1 import free
from runs.contributions.l01_rab15 import waiting, tfrc, apo
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorContact(BAF45Binding):
    source = "Assume one AP-1A per LZTFL1 with BBSome-like 1/(U T) capture and 2 T residence."


class TfrcReturn(Component):
    source = (
        "Use 1 T sorting at unit adaptor complex. Pool uncoating, "
        "transit and surface release in a 2 T delay borrowed from "
        "unit RAB15 return. No direct TFRC binding inferred."
    )
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    sort = cycle(rate=capture * pair * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, pair)])
    deliver = cycle(rate=release * loaded,
                    per_cycle=[move(1, loaded, receptor), form(1, ligand), form(1, pair)],
                    publish_extent=True)


pair = cell.stock(cytosol, "lztfl1_ap1a", U)
loaded = cell.stock(cytosol, "lztfl1_ap1a_tfrc_apo", U)
parts: tuple[Component, ...] = (
    AdaptorContact(scaffold=adaptor, partner=free, assembled=pair),
    TfrcReturn(pair=pair, cargo=waiting, loaded=loaded, receptor=tfrc, ligand=apo),
    Access(pool=free).named("cytosolic_lztfl1_access"),
    Access(pool=pair).named("ap1a_lztfl1_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, loaded: 0 * U}
