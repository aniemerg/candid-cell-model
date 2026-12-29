"""Conditional SMAD2-dependent MIXL1 induction supplies immature VEGFR2.

Q15796, PMID 15982639 and PMC3582033 support FoxH1 and Smad2/3
with Smad4 at the mouse Mixl1 response element. Select SMAD2 using
the existing nuclear pair equivalent. Start after TRIM33-dependent
opening and assume a permissive developmental context. Do not infer
Nodal input from a TGFBR1 pulse. PMID 22265737 identifies Flk1 as
a direct Mixl1 target in differentiating mouse ES cells. Transfer both
links to human only as an illustrative early mesoderm scenario.

Vary FOXH1 at equal nuclear pair input with both site pools at 0.001 U.
Compare the reporter and KDR precursor available to RNF121 and PDCL3.
Count FOXH1 in both MIXL1 site states, one pair only in the productive
state and one effective MIXL1 unit in each occupied KDR footprint.
Keep the separate AR context off. No new ligand or receptor activation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_foxh1 import fox
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbpms import imported
from runs.contributions.l09_rnf121 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MesodermSite(PromoterBinding):
    source = "Borrow SMAD reporter 1/(U T) accessible encounter and 2 T residence at each locus."


class MixlActivation(BAF45Binding):
    source = "PMC3582033. Assume FOXH1 first and match site kinetics for SMAD pair capture."


class MesodermOutput(MNTTemplate):
    source = "Assume rapid export and nuclear targeting of translated MIXL1. Use MNT completion share."


class KdrEntry(er.GipSignalRemoval):
    source = "P35968. Assume rapid targeting, borrow GIP Sec61 capture 1/(U T) and SPC 1/T maximum."


vacant, primed, induced, mix, site, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "mixl1_site", "mixl1_foxh1", "mixl1_foxh1_smad2_smad4", "mixl1", "kdr_site", "kdr_mixl1",
))
rna, gone, busy, message, inactive, engaged, cargo, held, signal = cyt = tuple(
    cell.stock(cytosol, key, U) for key in (
        "mixl1_mrna", "mixl1_inactive", "mixl1_ribosomes", "kdr_mrna", "kdr_inactive",
        "kdr_ribosomes", "targeted_kdr", "sec61_kdr", "kdr_signal_peptide",
    )
)
parts: tuple[Component, ...] = (
    MixlActivation(scaffold=primed, partner=imported, assembled=induced),
    *(RemodelerAccess(pool=s).named(f"mixl1_access_{i}") for i, s in enumerate((fox, primed, mix))),
    degradation(mix, 0.1 / T, source="Illustrative 10 T free MIXL1 lifetime."),
    *(part for gene, factor, empty, occupied, active, template, lost, ribosomes, output in (
        ("mixl1", fox, vacant, primed, induced, rna, gone, busy, mix),
        ("kdr", mix, site, bound, bound, message, inactive, engaged, cargo),
    ) for part in (
        MesodermSite(free=factor, vacant=empty, bound=occupied, opened=ac.opened,
                     closed=ac.closed).named(f"{gene}_binding"),
        MesodermOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=active, message=template).named(f"{gene}_template"),
        tr.MessageDecay(message=template, inactive=lost).named(f"{gene}_decay"),
        tr.Translation(message=template, free=tr.free, engaged=ribosomes,
                       product=output).named(f"translate_{gene}"),
    )),
    KdrEntry(cargo=cargo, channel=er.site, occupied=held, enzyme=er.active,
             processed=precursor, signal=signal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
