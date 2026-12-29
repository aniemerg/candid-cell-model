"""Conditional stress-fiber cohort. Compare S100P availability and
MYPT1-dependent phosphate return across LIMCH1 inputs. Here one
exposed MYH9 unit reports one eligible head and tail. Assume motor
partition between tail-exposed and stress-fiber states, without
competition for the same binding epitope. Count one regulatory light
chain in the diphospho state and two bound phosphates until editing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_s100p import tail
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l02_mypt1 import active, modified, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HeadContact(SkaPairing):
    source = (
        "PMID 28228547 HeLa NM-IIA association and increased regulatory "
        "light chain diphosphorylation. Match S100P 1/(U T) binding "
        "and 0.5/T release. No scaling from liver totals."
    )


class SecondMark(Component):
    source = (
        "PMC7939566 MRLC Ser19 and Thr18. Assume ROCK2 mediates the "
        "LIMCH1-supported increment with local RhoA and head occupancy "
        "half-scales 1 U. Dilute transfer 1/(U² T) and sequential "
        "MYPT1-PP1 editing 1/(U T) borrowed from the first-site cycle. "
        "LIMCH1 is a regulator. Water buffered."
    )
    heads: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    erase: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    _local = enzyme * rho / (1 * U + rho) * heads / (1 * U + heads)
    add_mark = cycle(rate=transfer * _local * single * atp,
                     per_cycle=[move(1, single, double), move(1, atp, adp)], publish_extent=True)
    edit = cycle(rate=reset * erase * double, per_cycle=[move(1, double, single), form(1, pi)])


free, bound, double = (cell.stock(cytosol, name, U) for name in
    ("free_limch1", "limch1_myh9", "smooth_rlc_pp"))
parts: tuple[Component, ...] = (
    HeadContact(first=free, second=tail, pair=bound),
    Access(pool=tail).named("myh9_exposed_access"),
    Access(pool=modified).named("smooth_rlc_p_access"),
    SecondMark(heads=bound, enzyme=kinase, rho=signal, erase=active, single=modified,
               double=double, atp=atp_c, adp=adp_c, pi=phosphate_c).named("limch1_secondmark"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, double: 0 * U}
