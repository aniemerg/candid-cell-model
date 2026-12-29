"""RNF43 held on LGR5 by RSPO1 tags itself and leaves the surface.

Reactome R-HSA-4641246 (release 99, plasma membrane): in the
RSPO:LGR:ligase complex ZNRF3 or RNF43 autoubiquitinates, which
promotes internalization of the complex and clears the ligase from
the membrane. PMID 22575959 (cultured cells): R-spondin induces
association of ZNRF3 with LGR4 and membrane clearance of ZNRF3.
Applying this to RNF43 (Q68DV7) on LGR5 follows Reactome's set and
is an assumption. No rate is reported.

l09_znrf3 and l06_rspo1 already do this for ZNRF3 on LGR6 and LGR4,
and l02_rspo3_lgr6 internalizes RNF43 with RSPO3 and LGR6. The
LGR5:RSPO1:RNF43 bridge of l02_lgr5 only formed and fell apart. Add
its commitment: the bridged RNF43 takes one charged package on
itself and the whole bridge is withdrawn, with no return during a
pulse, as l09_znrf3 assumes for ZNRF3.

Release of the bridge is the reuse route. It returns RNF43 to the
surface pool that marks WNT3A:FZD:LRP6 in l09_rnf43, and LGR5 with
RSPO1 to their pair. Tagging closes that route, so less RNF43 comes
back and the Frizzled cohort lasts longer. One LGR5 and one RSPO1
go inside with each ligase and are not released, so LGR5 uptake in
l11_lgr5_entry sees fewer pairs. Silent without RSPO1, LGR5 and
surface RNF43.

Compare marked WNT3A:FZD:LRP6 and free RNF43 at equal RSPO1 across
LGR5 supplies. Count RNF43, LGR5 and RSPO1 in the marked and
internal stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l02_lgr5 import bridge
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BridgedLigaseWithdrawal(Component):
    source = (
        "R-HSA-4641246, PMID 22575959. Assumed, the ZNRF3 values of "
        "l09_znrf3: transfer 1/(U T) at unit donor, one package per "
        "event, and surface withdrawal in 1 T."
    )
    bridged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    withdrawal = parameter(1 / T, nonnegative=True)
    tag = cycle(rate=transfer * bridged * donor,
                per_cycle=[move(1, bridged, marked), spend(1, donor)], publish_extent=True)
    enter = flow(source=marked, target=internal, rate=withdrawal * marked, publish_total=True)


marked = cell.stock(cytosol, "surface_lgr5_rspo1_ub_rnf43", U)
internal = cell.stock(cytosol, "internal_lgr5_rspo1_ub_rnf43", U)
parts: tuple[Component, ...] = (
    BridgedLigaseWithdrawal(bridged=bridge, donor=donor, marked=marked,
                            internal=internal).named("l09_lgr5_rnf43_withdrawal"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, internal: 0 * U}
