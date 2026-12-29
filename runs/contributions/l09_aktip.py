"""Q9H8T0. PDB 8QAT, doi:10.1038/s41594-024-01418-z human
FTS:HOOK3:FHIP1B architecture. Transfer the 1:2:1 composition
to two alternatives from eLife 74538 as an explicit hypothesis.
Count one AKTIP per FHIP partner and per finished adaptor through
motor and HOPS engagement. Compare RAB1A tubule arrival with
FHIP1A cargo at equal available AKTIP. Model structural recruitment
only. No ubiquitin conjugation inferred from the E2-like fold.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_hook2 import adaptor as two
from runs.contributions.l09_spop import Assembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fhf import adaptor as one
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FhipSelection(InhibitorBinding):
    source = (
        "Assume FTS pairs with either FHIP before HOOK recruitment. "
        "Borrow 1/(U T) encounter and 0.5/T release from HOPS "
        "retention, with no assigned isoform preference."
    )


class HookCommitment(Assembly):
    source = (
        "Assume preformed HOOK dimers. Match the 1 T unit-input "
        "motor encounter, leaving activation implicit. Extra finite "
        "subunits feed existing assembled adaptor turnover."
    )


fts = cell.stock(cytosol, "free_aktip", U)
parts: tuple[Component, ...] = (Access(pool=fts).named("aktip_access"),)
start: dict[Stock, Quantity] = {fts: 0 * U}
for i, target in ((1, one), (2, two)):
    partner, pair, dimer = (cell.stock(cytosol, name, U) for name in (
        f"free_fhip{i}a", f"aktip_fhip{i}a", f"available_hook{i}_dimer",
    ))
    parts += (
        FhipSelection(inhibitor=fts, partner=partner, bound=pair).named(f"aktip_select_fhip{i}a"),
        Access(pool=pair).named(f"aktip_fhip{i}a_access"),
        HookCommitment(core=pair, adaptor=dimer, active=target).named(f"aktip_recruit_hook{i}"),
    )
    start.update({s: 0 * U for s in (partner, pair, dimer)})
