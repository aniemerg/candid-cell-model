"""Vary nucleolar NVL at fixed additional LSU precursor and follow
DNTTIP2 spacer disposal. Count bound pre-rRNA once toward large subunit
sets, and bound enzyme and exosome once each toward their own totals.
This pulse replaces equivalent remainder input. Final ERI1 trimming is separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_utpa import mtr4
from runs.contributions.l09_turnover import Access
from runs.contributions.l04_zcchc7 import rrp6
from runs.contributions.l05_processome import remainder
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NucleolarProcessing(Component):
    source = (
        "O15381, PMID 26166824 supports nucleolar NVL2 association with "
        "nuclear exosome and ATPase involvement in 28S and 5.8S processing. "
        "Assume one active NVL assembly and one exosome per selected "
        "precursor set. MPP6 buffered. Use effective ATP debit "
        "of one per remodeling event, independent of unknown site cycles. "
        "Pool end processing into one release, omitting excised residues. "
        "Borrow DDX51 nucleotide access, 1 T unit-input steps and 2/T "
        "free NVL access including loss."
    )
    enzyme: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    # PMID 29107693 and 26456651, WDR74 release from MTR4 depends
    # on NVL2 activity. Assume one each per selected particle,
    # encounter at 1/T with unit pools and joint recovery at release.
    # The order models occupancy, not the time of first WDR74 binding.
    scaffold: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * scaffold * helicase * substrate,
                    per_cycle=[move(1, substrate, presented), spend(1, scaffold), spend(1, helicase)])
    assemble = cycle(rate=binding * enzyme * exosome * presented,
                     per_cycle=[move(1, presented, occupied), spend(1, enzyme), spend(1, exosome)])
    release = cycle(rate=turnover * occupied * atp,
                    per_cycle=[move(1, occupied, product), form(1, enzyme), form(1, exosome),
                               form(1, scaffold), form(1, helicase),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


active, substrate, bound = (
    cell.stock(nucleus, name, U) for name in
    ("active_nucleolar_nvl2", "exosome_pending_lsu_rrna", "nvl2_exosome_pre_lsu")
)
# Count one WDR74 and MTR4 in presented and bound. Compare early
# spacer excision in l04_utpa with identical LSU pulse across NVL2.
wdr74 = cell.stock(nucleus, "free_nucleolar_wdr74", U)
presented = cell.stock(nucleus, "wdr74_mtr4_pre_lsu", U)
route = NucleolarProcessing(enzyme=active, exosome=rrp6, substrate=substrate, occupied=bound,
                            scaffold=wdr74, helicase=mtr4, presented=presented,
                            product=remainder, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.025 * U / T, source="Borrow DNTTIP2 0.25 U idle scale.")
loss = degradation(active, 0.1 / T, source="Borrow DDX51 free lifetime 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0.25 * U, substrate: 0 * U, bound: 0 * U}
parts += (
    Access(pool=mtr4).named("nucleolar_mtr4_access"),
    Access(pool=wdr74).named("wdr74_access"),
    synthesis(wdr74, 0.1 * U / T, source="Balance at assumed unit pool like MTR4."),
    degradation(wdr74, 0.1 / T, source="Borrow MTR4 free lifetime 10 T."),
)
start.update({wdr74: 1 * U, presented: 0 * U})
