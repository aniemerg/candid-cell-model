"""MAR07881. Compare mobile NDPK for DAB2 pits and ATP recovery
at matched dITP as nuclear entry varies. Assume rapid nucleotide
exchange through pores as in l10_nuclear_dtymk. Count dIDP + dITP
+ dIMP and ATP + ADP separately. Each hydrolysis releases one PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_glycan import kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_itpa import active, ppi, itp
from runs.contributions.l10_ndpk_dt import DeoxynucleotideExchange
from runs.contributions.l10_nuclear_dtymk import DtymkPartition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NmePartition(DtymkPartition):
    source = (
        "P15531/P22392 nuclear activity per MAR07881. As for pit NME1, "
        "draw from mobile NDPK, with turnover outside nucleus. Assume "
        "1 T residence like DTYMK, entry conditional on nuclear scenario."
    )


class DeoxyInosineHydrolysis(Component):
    source = (
        "PMID 11278832 human ITPA dITP Km 0.31 mM at local 0.1 mM/U. "
        "Borrow ribo-ITP 1/T turnover and assume competitive inhibition "
        "by ITP at its 0.51 mM Km. Intended for an isolated dITP pulse "
        "since reciprocal competition on ribo-ITP is omitted. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recover = cycle(rate=turnover * enzyme * substrate /
                    (3.1 * U * (1 + competitor / (5.1 * U)) + substrate),
                    per_cycle=[move(1, substrate, product), form(1, released)], publish_extent=True)


local = cell.stock(nucleus, "active_nme_ndpk", U)
dimp, didp, ditp = (cell.stock(cytosol, name, U) for name in ("dimp", "didp", "ditp"))
partition = NmePartition(free=kinase, local=local)
# Borrow dTDP exchange unit equilibrium and 1/T, Mg buffered.
route = DeoxynucleotideExchange(mobile=local, ad=adp_c, at=atp_c, td=didp, tt=ditp).named("nme_ditp")
parts: tuple[Component, ...] = (
    partition, route, Access(pool=ditp).named("ditp_access"),
    DeoxyInosineHydrolysis(enzyme=active, substrate=ditp, competitor=itp, product=dimp, released=ppi),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (local, dimp, didp, ditp)}
