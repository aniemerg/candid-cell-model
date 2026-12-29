"""Restrict a conditional SF-1 response to the unmasked promoter fraction.

P51843 GO:0003714. Protein interaction work (PMID 9566914) motivates
DAX-1 binding to SF-1 with implicit N-CoR. Mouse expression and tsa201
promoter experiments (PMC35455) motivate a CYP19A1 reporter, without
generalizing repression to every steroidogenic promoter. Assume transfer
to a permissive human locus. No protein or hormone production inferred.
Use the shared E2F-like promoter kinetics and NAB1 masking scale. Supply
a fixed SF-1 cohort, with optional repression-competent nuclear DAX-1.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_nab1 as nab, l04_nkx28 as sites, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class SF1Binding(sites.PromoterBinding):
    source = "PMC35455. Model SF-1 binding first, with other promoter factors implicit."


class DAXMask(nab.EGRMask):
    source = "PMID 9566914. DAX-1 masks SF-1 and must depart before promoter release."


class SF1Access(Component):
    source = "Assume the same two exits per T ceiling as E2F3 occupancy."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


class AromataseReporter(mnt.MNTTemplate):
    source = "PMC35455. Follow only the SF-1-dependent CYP19A1 completion share."


sf1 = cell.stock(nucleus, "available_nr5a1", U)
dax1 = cell.stock(nucleus, "available_nr0b1", U)
vacant = cell.stock(nucleus, "cyp19a1_vacant", U)
bound = cell.stock(nucleus, "cyp19a1_sf1", U)
blocked = cell.stock(nucleus, "cyp19a1_sf1_dax1", U)
rna = cell.stock(nucleus, "cyp19a1_reporter_rna", U)
parts: tuple[Component, ...] = (
    SF1Binding(free=sf1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    DAXMask(repressor=dax1, exposed=bound, masked=blocked),
    SF1Access(available=bound),
    AromataseReporter(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=bound, message=rna,
    ),
)
start: dict[Stock, Quantity] = {
    sf1: 0.5 * U, dax1: 0 * U, vacant: 0.001 * U, bound: 0 * U, blocked: 0 * U, rna: 0 * U,
}
