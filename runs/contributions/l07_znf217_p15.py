"""SMAD2 and ZNF217 partition CDKN2B sites upstream of cyclin D1.

O75362 PMID 18625718 reports ZNF217 departure and SMAD2 arrival
at p15 in human HaCaT cells. Represent exchange by competition for
an accessible footprint, without inferring direct displacement.
Select the existing CtBP1-CoREST assembly, and require permissive
DNA partners for SMAD2. Carry the same K4 oxidation capacity as at
CDH1 without inferring local acetylation. PMID 9111314 supports
p15-CDK4 association and reduced cyclin D1 capture in human mammary
epithelium. Transfer only the binding competition to this scenario.

Vary ZNF217 at 0.001 U responsive sites and equal TGFBR1 input.
Compare CDH1 occupancy and newly assembled cyclin D1-CDK4 after
CDC37 release. One p15 holds one CDK4. Repressed and induced sites
hold one complete repressor set and one SMAD pair respectively.
Keep basal CDKN2B expression and CDK6 outside the inducible cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_znf217 as z, transcription as tx, translation as tr
from runs.contributions.l02_cdc37 import released
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput, imported
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class InkCapture(BAF45Binding):
    source = "PMID 9111314. Match cyclin D1 capture at 1/(U T), assume reversible 2 T dwell."


vacant, blocked, induced = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "cdkn2b_site", "cdkn2b_znf217_ctbp1_corest", "cdkn2b_smad2_smad4",
))
message, inactive, busy, p15, held = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "cdkn2b_mrna", "cdkn2b_inactive", "cdkn2b_ribosomes", "p15ink4b", "p15ink4b_cdk4",
))
parts: tuple[Component, ...] = (
    z.Znf217Capture(factor=z.factor, ctbp=z.ctbp1, corest=z.lsd.corest, site=vacant, bound=blocked,
                    opened=ac.opened, closed=ac.closed).named("cdkn2b_repression"),
    z.lsd.K4Oxidation(active=blocked, zero=z.lsd.me0, mono=z.lsd.me1, di=z.lsd.me2,
                      carbon=z.lsd.released, oxidant=z.lsd.peroxide).named("cdkn2b_k4"),
    ReporterBinding(free=imported, vacant=vacant, bound=induced, opened=ac.opened,
                    closed=ac.closed).named("cdkn2b_induction"),
    ReporterOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=induced, message=message).named("cdkn2b_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("cdkn2b_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=p15).named("translate_cdkn2b"),
    InkCapture(scaffold=released, partner=p15, assembled=held),
    degradation(p15, 0.1 / T, source="Borrow 10 T CDK4 lifetime for free inhibitor, bound protected."),
    *(RemodelerAccess(pool=s).named(f"cdkn2b_access_{i}")
      for i, s in enumerate((vacant, z.factor, released, p15))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
