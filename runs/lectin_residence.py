"""A shared glycan-processing step for distinct client proteins.

Start from one Glc2Man9GlcNAc2 site per chain after the first glucose
has already been removed. If a prior disulfide route exists, choose an
exposed site on the product of its last exchange. This ordering and the
use of a single sentinel site per chain are assumptions. Unmodified and
skipped-site products do not enter this route.

SecondGlucoseWindow accounts for reversible malectin binding, sequential
occupancy of the same glucosidase II and return of two glucose molecules.
One calnexin is held during an encounter. A bypass competes for the very
same monoglucosylated substrate if a pass without capture is permitted.

A UGGT client at Glc0 is treated as provisionally eligible for re-entry.
Binding is reversible. Transfer of a new glucose returns the client to
Glc1 and releases the enzyme. Each repeat consumes one luminal UDP-glucose
and produces one UDP and ultimately one extra glucose. Donor supply and
UDP recycling belong to l02_uggt2. Keep free catalysts and carriers in
their existing pools and protect bound forms until release. A completed
pass is a kinetic state. Neither native folding nor activity is inferred.
"""

from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l02_loop_ganab as trimming, l02_uggt2 as lumen
from runs.contributions import l10_uggt1, l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import HoldClient
from runs.protein_turnover import degradation


class Progression(Component):
    source = "Assume an exposed glycan can progress without a lectin encounter."
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    proceed = flow(source=before, target=after, rate=rate * before, publish_total=True)


class Reglucosylation(Component):
    source = (
        "Adams et al., eLife 63997, Figure 2. Assume a single occupied "
        "substrate and one monoglucosylated product. Borrow the dilute "
        "donor dependence of l02_uggt1. No estimate of misfolded fraction."
    )
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    restore = cycle(
        rate=transfer * donor * bound,
        per_cycle=[move(1, bound, marked), move(1, donor, udp), form(1, free)],
        publish_extent=True,
    )


@dataclass(frozen=True)
class Passage:
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]
    trimmed: Stock
    available: Stock


def passage(gene: str, initial: Stock, *, route: str, encounter: Quantity, trim: Quantity,
            release: Quantity, final_cut: Quantity, bypass: Quantity,
            paralogs: tuple[int, ...], rebind: Quantity) -> Passage:
    """Carry one named client through successive active sites and track its exit."""
    prefix = "er_" + gene.lower() + "_lectin_"
    start: dict[Stock, Quantity] = {}

    def new(label: str) -> Stock:
        stock = cell.stock(cytosol, prefix + label, U)
        start[stock] = 0 * U
        return stock

    g1, after, g0 = new("glc1"), new("after_window"), new("glc0")
    # This component owns only the new G2 allocation, specific to the client.
    parts: list[Component] = [
        trimming.SecondGlucoseWindow(
            g2=initial, lectin=trimming.free, retained=new("malectin"),
            hydrolase=trimming.enzyme, engaged=new("ganab_first"), g1=g1,
            canx=trimming.canx, bound=new("calnexin"), after=after,
            last=new("ganab_second"), g0=g0, sugar=trimming.glucose,
            capture=encounter, processing=trim, release=release, trim=final_cut,
        ).named(prefix + "window"),
    ]
    if bypass.value:
        parts.extend((
            Access(pool=g1).named(prefix + "glc1_access"),
            Progression(before=g1, after=after, rate=bypass).named(prefix + "skip"),
        ))

    if paralogs:
        parts.append(Access(pool=g0).named(prefix + "glc0_access"))
    for number in paralogs:
        enzyme = {1: l10_uggt1.uggt1, 2: lumen.enzyme}[number]
        label = "uggt" + str(number)
        key = prefix + label
        occupied = new(label + "_occupied")
        parts.extend((
            HoldClient(enzyme=enzyme, client=g0, occupied=occupied,
                       association=rebind, dissociation=0.5 / T).named(key + "_recognition"),
            Access(pool=occupied).named(key + "_access"),
            Reglucosylation(bound=occupied, donor=lumen.donor, udp=lumen.udp,
                            free=enzyme, marked=g1).named(key + "_return"),
        ))

    available = new({"golgi": "golgi", "local": "resident", "unresolved": "unsorted"}[route])
    if route == "golgi":
        parts.append(coat.Budding(cargo=g0, capacity=coat.free, loaded=new("copii"),
                                  outbound=new("outbound"), arrived=available).named(prefix + "export"))
    else:
        # Release from the eligible state commits this client to exit the window.
        from runs.expression_sources import Delivery

        parts.append(Delivery(incoming=g0, ready=available).named(prefix + "release"))
    parts.append(degradation(available, 0.05 / T, source="Assume a 20 T mean residence after exit."))
    return Passage(tuple(parts), start, g0, available)
