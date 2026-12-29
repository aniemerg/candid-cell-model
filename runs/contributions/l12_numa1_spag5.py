"""UPB-Q14980-Q96R06. Spindle NuMA holds Astrin and is withheld from LGN.

PMID 27462074 (Chu et al. 2016, J Biol Chem 291:20055; human mitotic
cells). The NuMA C-terminal region binds Astrin and recruits it to
spindle microtubules. NuMA depletion lowers spindle Astrin. The LGN
N terminus, which also blocks NuMA microtubule binding, competes with
Astrin for NuMA. The record could not be re-read while writing. These
points are from its title and abstract as recalled and need a check.

Retention at the spindle draws on two shared pools. A mitotic NuMA
dimer holding Astrin is not available to cortical GPSM2 in l12_numa1
or to the 4.1G sites in l12_epb41l2_numa, which is the reported
competition. The held Astrin-SKAP complex is not available to engaged
KMN in l12_spag5 or to EB1 tips in l12_knstrn. Compare cortical NuMA
and dynein loading, and kinetochore Astrin with its PP1, as Astrin
varies at matched NuMA and polymer.

Exclusion of held NuMA from the spindle-end route in l01_numa_end and
of held Astrin from kinetochores follows from counting each unit once.
Neither is a reported finding. No checkpoint effect is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l12_numa1 import numa
from runs.contributions.l12_spag5 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleAstrin(Component):
    source = (
        "PMID 27462074, qualitative. No affinity or rate was taken "
        "from it. Assumed on the illustrative U, T scale: one "
        "Astrin-SKAP complex per NuMA dimer, the 1 T unit encounter "
        "and 2 T residence of the cortical NuMA route in l12_numa1, "
        "and microtubule dependence as a 1 U polymer half effect, the "
        "proxy l12_knstrn uses. Polymer is read and not consumed."
    )
    numa: Stock = reads_amount(U)
    astrin: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * numa * astrin * tracks / (1 * U + tracks),
                    per_cycle=[move(1, numa, held), spend(1, astrin)], publish_extent=True)
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, numa), form(1, astrin)])


held = cell.stock(cytosol, "spindle_numa_astrin_skap", U)
parts: tuple[Component, ...] = (
    SpindleAstrin(numa=numa, astrin=free, tracks=polymer, held=held).named("l12_numa1_spag5_spindle"),
)
# Held counts one NuMA dimer and one Astrin-SKAP complex. Both free pools
# are declared, started and shared by their owners. Measured hepatocyte
# NUMA1 half-lives (PMID 29449567: 21.5 and 23.1 h) are interphase values
# with no mapping to T and set no mitotic exchange rate, as in l12_numa1.
start: dict[Stock, Quantity] = {held: 0 * U}
