"""Late endosomal retrieval of a finite pulse of cargo-bearing membrane.

CPX-5181 Description, Complex assembly (ECO:0005547) motivate reversible
use of intact AP-5 coat units. Hirst et al., PMC5806898 Fig. 3, observed
impaired juxtanuclear CIMPR retrieval in AP5Z1 knockout HeLa cells.
Borrow direction and residual traffic only. Golgi delivery is a proxy
for the unresolved destination. Carrier shape and copy numbers unknown.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions import l11_cog as g
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Retrieval(Component):
    source = (
        "CPX-5181 roster 1:1:1:1. Count reusable preassembled coat equivalents, "
        "one per cargo unit until uncoating. SPG11/15 and other sorting factors "
        "implicit. Assume a parallel AP-5 independent retrieval route."
    )
    membrane: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    budding: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    # At 0.25 U coat take a 0.25/T initial capture hazard and a smaller
    # 0.1/T background to resolve both paths in a 4 T pulse. All synthetic.
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    background = parameter(0.1 / T, nonnegative=True)
    bud = cycle(
        rate=capture * coat * membrane,
        per_cycle=[spend(1, coat), spend(1, membrane), form(1, budding)],
    )
    uncoat = cycle(
        rate=release * budding,
        per_cycle=[spend(1, budding), form(1, coat), form(1, mobile)],
        publish_extent=True,
    )
    bypass = flow(source=membrane, target=mobile, rate=background * membrane)


class Arrival(Component):
    source = (
        "Assume one route-specific SNARE set per arrival. Borrow the 2/(U T) "
        "pairing estimate from l11_cog, lumping tether capture into pairing. "
        "Use the same active NSF and ATP supply for subsequent disassembly, "
        "without treating these as intra-Golgi vesicles."
    )
    mobile: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    pairing = parameter(2 / (U * T), nonnegative=True)
    fuse = cycle(
        rate=pairing * mobile * ready,
        per_cycle=[spend(1, mobile), spend(1, ready), form(1, arrived), form(1, cis)],
    )


# Membrane-associated states use the cytosolic face convention of l11_cog.
membrane = cell.stock(cytosol, "late_endosome_retrieval_pulse", U)
coat = cell.stock(cytosol, "available_ap5", U)
budding = cell.stock(cytosol, "ap5_coated_carriers", U)
mobile = cell.stock(cytosol, "retrieval_carriers", U)
arrived = cell.stock(cytosol, "retrieved_golgi_pulse", U)
ready = cell.stock(cytosol, "retrieval_ready_snares", U)
cis = cell.stock(cytosol, "retrieval_cis_snares", U)
sorting = Retrieval(membrane=membrane, coat=coat, budding=budding, mobile=mobile)
arrival = Arrival(mobile=mobile, ready=ready, cis=cis, arrived=arrived)
reuse = g.SnareReuse(nsf=g.nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c).named("retrieval_nsf")
parts: tuple[Component, ...] = (sorting, arrival, reuse)
# Comparison adds the pulse. No assumed endogenous cargo load.
start: dict[Stock, Quantity] = {
    membrane: 0 * U, coat: 0.25 * U, budding: 0 * U, mobile: 0 * U,
    arrived: 0 * U, ready: 0.25 * U, cis: 0 * U,
}
