"""ITCH tags free Deltex and sends it to the lysosome.

Reactome R-HSA-1912357 (release 99, cytosol): ITCH (Q96J02)
ubiquitinates DTX, a set that includes DTX1 and DTX4. PMID 17028573
(transfected cultured cells, Deltex-1): Itch binds Deltex, builds
Lys29-linked chains on it and the tagged Deltex is degraded through
the lysosome. No rate is reported. Extending the DTX1 result to
DTX4 (Q9Y2E6) follows Reactome's set and is an assumption.

Use the ITCH of l09_arrdc1 on the two free Deltex stocks the cell
holds: DTX4 of l09_dtx4 and DTX1 of l09_eif3f. In the HECT order of
l09_numb_itch, ITCH docks one Deltex, one charged UBE2D loads the
ligase and leaves as free E2, transfer frees ITCH and leaves tagged
Deltex. Delivery takes one fusion-ready lysosome slot from
l09_reformation, as ITCH-sorted NOTCH1 does in l09_arrdc1. One
effective ubiquitin stands for the Lys29 chain. Luminal digestion is
not resolved, so the delivered stock is terminal.

Reuse competes at docking: an escaped Deltex returns to NOTCH1
tagging and uptake (DTX4) or to stub editing (DTX1). Deltex bound to
NOTCH1 is not exposed. ITCH held here is withheld from NUMB, GLI1,
ERBB4 and arrestin-selected NOTCH1. Silent without the optional ITCH
and Deltex pulses.

Compare DTX4-dependent NOTCH1 entry, stub supply and lysosome slots
left for other cargo at equal Deltex across ITCH inputs. Count each
Deltex and ITCH in docked and thioester stocks, Deltex in tagged and
delivered stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_dtx4 import active as dtx4
from runs.contributions.l09_eif3f import scaffold as dtx1
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_uba1 import charged, e2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ItchDeltexDisposal(Component):
    source = (
        "R-HSA-1912357, PMID 17028573. Assumed, borrowed from "
        "l09_numb_itch and l09_arrdc1: docking 1/(U T), escape 0.5/T, "
        "surrogate UBE2D loading 1/(U T), HECT transfer 1/T and "
        "1/(U T) delivery per fusion-ready slot. The E2 that "
        "builds Lys29 chains with ITCH was not identified."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, docked)])
    leave = cycle(rate=escape * docked,
                  per_cycle=[spend(1, docked), form(1, ligase), form(1, client)])
    load = cycle(rate=loading * docked * donor,
                 per_cycle=[move(1, docked, thioester), move(1, donor, discharged)])
    tag = cycle(rate=transfer * thioester,
                per_cycle=[move(1, thioester, tagged), form(1, ligase)], publish_extent=True)
    deliver = cycle(rate=transit * tagged * ready,
                    per_cycle=[move(1, tagged, delivered), move(1, ready, spent)],
                    publish_extent=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, client in (("dtx4", dtx4), ("dtx1", dtx1)):
    docked, thioester, tagged = states = tuple(cell.stock(cytosol, name + label, U) for name in (
        "itch_", "ub_itch_", "itch_tagged_"))
    delivered = cell.stock(lysosome, "itch_tagged_" + label, U)
    parts += (
        ItchDeltexDisposal(ligase=itch, client=client, docked=docked, donor=charged,
                           discharged=e2, thioester=thioester, tagged=tagged, ready=ready,
                           spent=spent, delivered=delivered).named("l09_itch_" + label + "_disposal"),
    )
    start.update({s: 0 * U for s in (*states, delivered)})
