"""P07093 SERPINE2 (protease nexin-1). Which proteases does it remove,
and what does heparan sulfate binding change?

PMID 3997857 (purified human fibroblast nexin): 1:1 complexes with
thrombin, urokinase, plasmin and trypsin, with association constants
of the order 1e5 to 1e6 per M per s. PMID 2642483: nexin bound to the
fibroblast surface or matrix keeps its thrombin inhibition but no
longer inhibits urokinase or plasmin. PMIDs 19855083 and 17379830
(GO IDA) concern glycosaminoglycan binding and thrombin control in
platelets and with thrombomodulin. No constant is mapped to U.

Clients here: matrix active urokinase and plasmin of l01_plau. Free
nexin traps either one for good, shortening their free lifetime, so
less plasminogen is activated, less vitronectin unmasked and less
plasmin reaches proMMP1 and proMMP13. Nexin held on surface SDC1
heparan sulfate traps neither, so more surface HS spares both
proteases while the nexin occupies an SDC1 contact that collagen,
fibronectin and FGF2 also use.

Active thrombin has no stock in this cell. The accelerated thrombin
inhibition by HS-bound nexin is therefore unknown here, not zero.
Complex uptake through LRP1 is not modeled, so trapped complexes
accumulate. Nexin arrival is conditional at zero. Count nexin across
free, SDC1-held and both trapped forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_plau import enzyme as urokinase, product as plasmin
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NexinTrap(Component):
    source = (
        "Irreversible 1:1 serpin trapping. Assume equal 1/(U T) unit "
        "encounters for both proteases, matching the PAI-1 trap of "
        "l01_plau. The reported urokinase and plasmin constants are "
        "of similar size (PMID 3997857) but are not converted. Each "
        "trap removes one nexin and one protease."
    )
    inhibitor: Stock = reads_amount(U)
    urokinase: Stock = reads_amount(U)
    plasmin: Stock = reads_amount(U)
    trapped_urokinase: Stock = reads_amount(U)
    trapped_plasmin: Stock = reads_amount(U)
    trap = parameter(1 / (U * T), nonnegative=True)
    catch_urokinase = cycle(rate=trap * inhibitor * urokinase,
                            per_cycle=[move(1, urokinase, trapped_urokinase), spend(1, inhibitor)],
                            publish_extent=True)
    catch_plasmin = cycle(rate=trap * inhibitor * plasmin,
                          per_cycle=[move(1, plasmin, trapped_plasmin), spend(1, inhibitor)],
                          publish_extent=True)


class NexinHsHold(MatrixContact):
    source = (
        "PMID 2642483 surface binding. One nexin per effective SDC1 "
        "HS contact as in l02_sdc1. Borrow 1/(U T) encounter and 2 T "
        "residence. Held nexin is given no urokinase or plasmin "
        "activity. SDC1 stands for surface HS proteoglycan in general."
    )


nexin, held, with_urokinase, with_plasmin = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "external_serpine2", "sdc1_hs_serpine2",
        "matrix_plau_serpine2", "matrix_plasmin_serpine2",
    ))
parts: tuple[Component, ...] = (
    Access(pool=nexin).named("l02_serpine2_access"),
    NexinTrap(inhibitor=nexin, urokinase=urokinase, plasmin=plasmin,
              trapped_urokinase=with_urokinase,
              trapped_plasmin=with_plasmin).named("l02_serpine2_trap"),
    NexinHsHold(receptor=surface, matrix=nexin, bound=held).named("l02_serpine2_sdc1_hs"),
    synthesis(nexin, 0 * U / T, source="Conditional secretion of active nexin into the matrix."),
    degradation(nexin, 0.1 / T, source="Assume a 10 T free lifetime, as for extracellular PLAU."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
