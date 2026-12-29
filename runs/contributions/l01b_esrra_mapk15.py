"""UPB-P11474-Q8TD08. MAPK15 carries nuclear ERRalpha out through XPO1.

PMID 21190936 (Rossi et al. 2011, J Biol Chem; cultured human cells
including immortalized mammary cells): ERK8 (MAPK15) binds ERRalpha
through two LXXLL motifs, moves it from the nucleus to the cytoplasm
in a CRM1-dependent way, and thereby lowers its transcriptional
activity. The queue records PMID 12522104, 15337744 and 16150865
describe ERRalpha with PGC-1alpha, the activity that is lost. The
abstract reports no rate and does not say whether kinase activity is
needed, so no phosphate is transferred here.

One MAPK15 docks one free nuclear ERRalpha (l03_esrra receptor). The
pair leaves on one XPO1 and one Ran-GTP through the shared pore route
(l08_cby1 via l05_mitf_exit), so it competes with MITF, ERF, cyclin D1
and pre-60S export, and Ran-GTP is hydrolyzed by the existing route.
In the cytosol the pair separates. MAPK15 rejoins its pool and
ERRalpha joins the import-competent cytosolic pool (l03_esrra
precursor), which the existing 1/T import returns to the nucleus.
While MAPK15 is supplied, less ERRalpha is free in the nucleus for
its own promoter and for ACADM, SIRT3 and PERM1 with PGC-1alpha.

Assumed: the l09_ulk active MAPK15 pool is the form that binds and
reaches the nucleus fast enough to be read there. ERRalpha on DNA is
not taken. Paired and exported ERRalpha and MAPK15 escape the
first-order losses that act on their free forms. Count one ERRalpha
and one MAPK15 in each of the four new states, plus one XPO1 and one
Ran in the two transit states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_esrra import precursor, receptor
from runs.contributions.l05_mitf_exit import MitfExit, pore
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk import mapk15
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NuclearDocking(Component):
    source = (
        "PMID 21190936 LXXLL-dependent binding. Rates assumed: 1/(U T) "
        "encounter at unit partners and 2 T residence, the scales "
        "l03_esrra and its users borrow for ERRalpha contacts."
    )
    factor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * factor * kinase,
                 per_cycle=[spend(1, factor), spend(1, kinase), form(1, pair)],
                 publish_extent=True)
    unbind = cycle(rate=dissociation * pair,
                   per_cycle=[spend(1, pair), form(1, factor), form(1, kinase)])


class ErrPassage(MitfExit):
    source = (
        "PMID 21190936 CRM1 dependence. Borrow MITF capture, 0.5/T "
        "abort, 1.5/T passage and RanBP2 stripping unchanged."
    )


class CytosolicRelease(Component):
    source = (
        "Assume the exported pair separates with a 2 T mean residence "
        "and that released ERRalpha is import-competent. No retention "
        "site in the cytoplasm is resolved."
    )
    held: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    separate = cycle(rate=off * held,
                     per_cycle=[spend(1, held), form(1, returning), form(1, kinase)],
                     publish_extent=True)


pair = cell.stock(nucleus, "esrra_mapk15", U)
bound = cell.stock(nucleus, "xpo1_ran_esrra_mapk15", U)
arrived = cell.stock(cytosol, "xpo1_ran_esrra_mapk15", U)
outside = cell.stock(cytosol, "esrra_mapk15", U)
parts: tuple[Component, ...] = (
    NuclearDocking(factor=receptor, kinase=mapk15, pair=pair).named("l01b_esrra_mapk15_docking"),
    Access(pool=pair).named("l01b_esrra_mapk15_pair_access"),
    ErrPassage(cargo=pair, bound=bound, receptor=pore.xpo1, ran=pore.ran_gtp, arrived=arrived,
               ranbp2=pore.ranbp2, stripped=pore.stripped,
               outside=outside).named("l01b_esrra_mapk15_passage"),
    CytosolicRelease(held=outside, returning=precursor,
                     kinase=mapk15).named("l01b_esrra_mapk15_release"),
)
# Compare free nuclear ERRalpha, occupied ERRalpha promoters and free
# XPO1 across MAPK15 pulses at fixed PGC-1alpha.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, bound, arrived, outside)}
