"""Q96JM7. Partition L3MBTL3 between DCAF5 and RBPJ repression.

PMID 29030483, human cell ChIP and competition experiments, supports
HES1 occupancy, exclusion of NICD and KDM1A recruitment. Assume free
reader can exchange with unassembled DCAF5 and recruits intact CoREST.
Keep shared K4 oxidation without claiming a measured locus-specific
mark change. Occupied HES1 loses basal and MAML2 access until release.

Compare HES1 message and DNMT1 tagging as NICD1 rises at fixed reader
input. Count one L3MBTL3 across receptor, ligase (including clients),
free reader, RBPJ pair and HES1 footprint. Retain l09_phf20l1 supply
and active ligase loss as the sole entry and exit for the cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_lsd1 as lsd
from runs.contributions.l04_hes5 import empty
from runs.contributions.l05_notch3 import rbpj
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_phf20l1 import receptor
from runs.nuclear_inventory import cell, nucleus


class ReaderContact(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T residence for either reader partner as for MAML2."


class HesSilencing(Component):
    source = "Assume cooperative capture on accessible HES1 at the MAML2 ternary assembly scale."
    pair: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * pair * enzyme * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, pair), spend(1, enzyme), spend(1, vacant), form(1, occupied)])
    leave = cycle(rate=off * occupied,
                  per_cycle=[form(1, pair), form(1, enzyme), form(1, vacant), spend(1, occupied)])


free, dcaf5, pair, bound = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_l3mbtl3", "free_dcaf5", "rbpj_l3mbtl3", "hes1_rbpj_l3mbtl3_corest",
))
parts: tuple[Component, ...] = (
    ReaderContact(scaffold=free, partner=dcaf5, assembled=receptor).named("dcaf5_reader"),
    ReaderContact(scaffold=free, partner=rbpj, assembled=pair).named("rbpj_reader"),
    HesSilencing(pair=pair, enzyme=lsd.corest, vacant=empty, occupied=bound,
                 opened=ac.opened, closed=ac.closed),
    lsd.K4Oxidation(active=bound, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("hes1_k4"),
    *(RemodelerAccess(pool=s).named(f"l3mbtl3_access_{i}") for i, s in enumerate((receptor, free, pair))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
