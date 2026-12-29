"""PMID 22518138 SUN2 trimer and three KASH peptides. Transfer
that minimal geometry to SYNE3 alpha as a paralogy assumption.
Use the cytosolic envelope index with SUN2 in trimers and SYNE3
in chains. Avoid requiring zinc or a second trimer for this branch.

At matched SYNE3 vary free SUN2 trimers and compare SUN1 assembly,
lamin contact and IF-associated plectin capture. Count one trimer
and three chains in both states. Only linked retains plectin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_sun2 import sun
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_linc import syne, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EnvelopeTrimer(Component):
    source = (
        "Borrow l12_syne4_node effective 1/(U T) encounter per set "
        "of three and 2 T residence. Assume one accessible plectin "
        "site as in PMID 16330710 recruitment scenario with l12_linc "
        "1/(U T) capture and 0.2/T release. Plectin leaves first."
    )
    trimer: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * trimer * chains / 3,
                 per_cycle=[spend(1, trimer), spend(3, chains), form(1, complex_pool)])
    leave = cycle(rate=release * complex_pool,
                  per_cycle=[spend(1, complex_pool), form(1, trimer), form(3, chains)])


pair = cell.stock(cytosol, "sun2_trimer_syne3_alpha_triplet", U)
linked = cell.stock(cytosol, "sun2_syne3_alpha_if_plectin", U)
parts: tuple[Component, ...] = (
    EnvelopeTrimer(trimer=sun, chains=syne, complex_pool=pair),
    BAF45Binding(scaffold=pair, partner=mobile, assembled=linked,
                 release=0.2 / T).named("sun2_syne3_plectin"),
    Access(pool=pair).named("sun2_syne3_access"),
    Access(pool=syne).named("syne3_alpha_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, linked: 0 * U}
