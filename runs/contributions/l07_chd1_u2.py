"""A K4me3-bound CHD1 contact presents U2 to a nascent transcript.

R-HSA-9943567 and PMID 18042460. CHD1 associates with spliceosomal
factors and facilitates SF3a recruitment. Transfer the IRF1 observation
to an optional CDH11 reporter cohort, without inferring CDH11 as a
direct target. The 20–30% restoration in depleted extract (Fig 4D)
does not specify a cellular rate. Count one SF3a-competent particle
from the existing U2 inventory. Total hepatocyte SF3A1/A2 abundance
and half-lives cannot determine assembled U2 exposure in this context.

At matched K4me3, CDH11 promoter and limiting U2 compare absent and
unit eligible fraction. Follow ACTB recruitment, CDH11 splice timing
and export. A dock holds one U2, one CHD1 and one K4me3 site. Handoff
returns the intact reader contact and moves one existing RNA into the
same commitment as basal recruitment. Only downstream splicing recycles
that particle. No extra transcript or splice choice. Buffer ATP as in
the original CDH11 recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cdh11_splicing as gene
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l07_chd1 import contacts
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class U2Presentation(Component):
    source = (
        "PMID 18042460. Borrow 1/(U T) U2 encounter and 2 T reader "
        "dwell. Assume twofold local handoff versus basal commitment."
    )
    reader: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    dock: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    eligible = parameter(0, within=(0, 1))
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=eligible * association * reader * particle,
                    per_cycle=[move(1, reader, dock), spend(1, particle)])
    detach = cycle(rate=release * dock,
                   per_cycle=[move(1, dock, reader), form(1, particle)])
    deliver = cycle(rate=loading * dock * incoming,
                    per_cycle=[move(1, dock, reader), move(1, incoming, engaged)],
                    publish_extent=True)


dock = cell.stock(nucleus, "chd1_k4me3_u2", U)
start: dict[Stock, Quantity] = {dock: 0 * U}
presentation = U2Presentation(reader=contacts[2], particle=free_u2, dock=dock,
                              incoming=gene.nascent, engaged=gene.engaged)
parts: tuple[Component, ...] = (
    presentation,
    RemodelerAccess(pool=contacts[2]).named("chd1_k4me3_access"),
    RemodelerAccess(pool=dock).named("chd1_u2_access"),
    RemodelerAccess(pool=gene.nascent).named("cdh11_nascent_access"),
)
