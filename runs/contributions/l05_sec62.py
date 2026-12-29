"""Q99442, PMID 22375059 and doi:10.1038/ncomms10133 support
mammalian SEC62-dependent post-translational import. Use preproapelin
as a small completed substrate. doi:10.1002/1873-3468.13542 reviews
parallel routes. Select a SEC63/BiP-assisted cohort, assuming access
to the shared Sec61 channel when SRP cargo is absent from that site.
TRAP occupancy is unresolved. No second translating ribosome is used.

Compare proapelin arrival at Golgi and competing SRP delivery across
SEC62 input. Count one SEC62:SEC63 unit per site in use. Track one
cargo through signal removal, lumenal proapelin and COPII states.
Release one signal fragment and spend one ER ATP per completed passage
as an illustrative BiP minimum. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ficd import bip, atp_er, adp_er
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l06_srpsec61 import site
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApelinEntry(Component):
    source = "Borrow Sec61 unit-input handoff and completion times of 1 T."
    cargo: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bip: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    engage = cycle(rate=capture * cargo * adaptor * site,
                   per_cycle=[move(1, cargo, held), spend(1, adaptor), spend(1, site)])
    translocate = cycle(rate=transport * held * bip * atp,
                        per_cycle=[move(1, held, er), form(1, adaptor), form(1, site), form(1, signal),
                                   move(1, atp, adp), form(1, pi)], publish_extent=True)


# ER and Golgi indexing follows l02_fkbp2.
cargo, adaptor, held, er, signal, loaded, outbound, arrived = (cell.stock(cytosol, name, U) for name in (
    "preproapelin", "er_sec62_sec63", "sec61_sec62_preproapelin", "er_proapelin",
    "apelin_signal_fragments", "copii_proapelin", "outbound_proapelin", "golgi_proapelin",
))
parts: tuple[Component, ...] = (
    ApelinEntry(cargo=cargo, adaptor=adaptor, site=site, held=held, bip=bip,
                atp=atp_er, adp=adp_er, pi=pi, er=er, signal=signal),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=arrived).named("proapelin_export"),
    Access(pool=adaptor).named("sec62_access"),
    synthesis(adaptor, 0 * U / T, source="Optional SEC62 arrival paired with permissive SEC63."),
    degradation(adaptor, 0.05 / T, source="Match free Sec61 lifetime without converting hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, adaptor, held, er, signal, loaded, outbound, arrived)}
