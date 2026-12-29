"""Cooperative TEAD3 occupancy at a placental hCS-B enhancer.

Q99594 GO:0000981 ISA 637397. PMID 9148898 reports cooperative
hTEF-5 binding to tandem sites of the human hCS-B enhancer. Follow
one such pair per target unit. Assume only doubly occupied enhancers
contribute to an inducible Pol II fraction. Other placental factors
are permissive in this optional scenario. Basal transcription is outside
this cohort. No placental identity is inferred from other cell inputs.

Supply competent nuclear TEAD3 in the placental scenario. The conserved
factor count is free + single + twice double. The tandem element counts
once toward the 0.001 U promoter weight, matching the NR4A2 allocation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TandemBinding(Component):
    source = (
        "PMID 9148898. Match the TEAD1 on-rate per vacant site. Assume fourfold "
        "slower per-factor release in a pair. Two possible first arrivals or exits."
    )
    factor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    stabilization = parameter(0.25, within=(0, 1))
    first = cycle(
        rate=2 * association * empty * factor,
        per_cycle=[spend(1, empty), spend(1, factor), form(1, single)],
    )
    last_exit = cycle(
        rate=release * single, per_cycle=[spend(1, single), form(1, empty), form(1, factor)],
    )
    second = cycle(
        rate=association * single * factor,
        per_cycle=[spend(1, single), spend(1, factor), form(1, double)],
    )
    first_exit = cycle(
        rate=2 * release * stabilization * double,
        per_cycle=[spend(1, double), form(1, single), form(1, factor)],
    )


class PlacentalOutput(l04_mnt.MNTTemplate):
    source = "PMID 9148898. Count additional hCS-B transcripts at completion."


factor = cell.stock(nucleus, "competent_tead3", U)
empty = cell.stock(nucleus, "hcsb_vacant", U)
single = cell.stock(nucleus, "hcsb_single", U)
double = cell.stock(nucleus, "hcsb_double", U)
message = cell.stock(nucleus, "hcsb_induced_rna", U)
start: dict[Stock, Quantity] = {
    factor: 0 * U, empty: 0.001 * U, single: 0 * U, double: 0 * U, message: 0 * U,
}
binding = TandemBinding(factor=factor, empty=empty, single=single, double=double)
output = PlacentalOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=double, message=message,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=factor).named("tead3_access"),
    RemodelerAccess(pool=single).named("hcsb_single_access"), binding, output,
)
