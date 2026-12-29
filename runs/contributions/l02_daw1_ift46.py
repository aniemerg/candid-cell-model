"""UPB-Q8N136-Q9NQC8. DAW1 (ODA16) adapts an IFT-B launch slot for
packaged outer dynein arms, so arms load faster without it being
required.

PMID 18852297 (Ahmed et al. 2008, J Cell Biol): in Chlamydomonas,
ODA16 is needed for efficient outer row dynein transport into the
flagellum rather than for subunit preassembly or docking-site
formation, since dynein from oda16 extracts still binds docking
sites. ODA16 localizes like IFT proteins and its flagellar abundance
depends on IFT. Yeast two-hybrid with mammalian homologues
identified IFT46, an IFT complex B subunit, as a direct partner,
confirmed for the algal proteins by pull-down and
coimmunoprecipitation from flagellar extracts.

Coded here: one free DAW1 binds one basal launch slot of l11_cplane,
the IFT-B unit that l12_ift46_arl13b counts as holding IFT46, and an
adapted slot captures a packaged distal outer arm of l01_dnaaf9 with
one kinesin-2 at twice the unassisted coefficient, putting it on the
same IFT train that module already runs into the cilium. DAW1 stays
at the base and returns free; the slot travels inside the train and
comes back when the train arrives, as in the unassisted route.

So DAW1 raises arm delivery while competing for launch slots with
ARL13B entry, ciliary tubulin and the unassisted arm route, and the
packaged arm pool now has one allocation policy, added with its
owner in l01_dnaaf9. The unassisted launch is left in place, which
is why losing DAW1 here lowers efficiency rather than blocking
transport, the reported result.

Transferred from Chlamydomonas: only the mammalian two-hybrid pair is
human, and no affinity, rate or efficiency ratio is given anywhere,
so the twofold gain and the unit encounter are assumed. ODA16 riding
the train is reported but not counted, since the train's contents are
fixed by its owner: unknown here, not zero. Which IFT-B subunit makes
the contact in human cells is not separated, as in l12_ift46_arl13b.
DAW1 is absent by default, so the existing route is unchanged.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_dnaaf9 import packed, train
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_kif3 import motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cplane import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SlotAdaptor(SkaPairing):
    source = (
        "PMID 18852297 direct ODA16:IFT46 binding, mammalian two-hybrid. "
        "Assume one DAW1 per launch slot, 1/(U T) encounter and the 2 T "
        "residence l12_ift46_arl13b and l01_ska2 assume for such "
        "contacts. No affinity reported."
    )


class AdaptedLaunch(Component):
    source = (
        "PMID 18852297 efficient transport with ODA16. Borrow the "
        "l01_dnaaf9 launch form and double its 1/(U² T) coefficient, "
        "an assumed twofold gain standing for 'efficient'. The arm, "
        "kinesin and slot enter the train as in that route and DAW1 "
        "returns to the base. No measured ratio exists."
    )
    adapted: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    capture = parameter(2 / (U * U * T), nonnegative=True)
    launch = cycle(rate=capture * adapted * packed * kinesin,
                   per_cycle=[move(1, packed, train), spend(1, kinesin),
                              spend(1, adapted), form(1, factor)], publish_extent=True)


daw1, adapted = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_daw1", "ift46_daw1_launch_slot",
))
parts: tuple[Component, ...] = (
    Access(pool=daw1).named("l02_daw1_access"),
    Access(pool=adapted).named("l02_daw1_launch_slot_access"),
    SlotAdaptor(first=slots, second=daw1, pair=adapted).named("l02_daw1_ift46_slot"),
    AdaptedLaunch(adapted=adapted, packed=packed, kinesin=motor, train=train,
                  factor=daw1).named("l02_daw1_adapted_launch"),
    synthesis(daw1, 0 * U / T, source="Conditional motile-cilia DAW1 supply. Assumed."),
    degradation(daw1, 0.05 / T, source="Borrow the free DNAAF9 lifetime of 20 T."),
)
# Adapted counts one launch slot and one DAW1. Compare arrived arms and
# ciliary ARL13B as DAW1 varies at matched slots, kinesin and arms.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
