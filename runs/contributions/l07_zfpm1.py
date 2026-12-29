"""Erythroid GATA2 output conditional on GATA1, FOG1 and assembled NuRD.

Q8IX07. PMID 15920470 supports GATA1 occupancy, FOG1-dependent
deacetylation and repression at Gata2 in mouse erythroid cells. Test
the homologous human locus with an MTA2-containing NuRD. The choice
of paralogs, binding order and requirement for full occupancy to
silence are hypotheses. Count a single responsive element, keeping
the unresolved activator input constant and retaining pooled K27
activity rather than assigning residue specificity at this locus.

With 0.001 U responsive sites and the preadipocyte GATA2 pulse off,
compare FOG1 input with equal GATA1 and NuRD. Leave AKT2 and p42
inputs absent for this comparison. Follow cytosolic and imported
GATA2, ALAS2 competition and residual MTA2 assembly for MDM2.
All four promoter states sum to the site pulse. Count one GATA1
in each occupied site, one FOG1 in the last two and one complete
NuRD in the silent state. Reuse GATA2 import and loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_gata2 import plain
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ikaros import gata1
from runs.contributions.l07_mta2 import assembled
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class FogContact(NucleosomeContact):
    source = "PMID 15920470. Match NACC2 recruitment 1/(U T) and 2 T mean residence."


class GataTwoOutput(Component):
    source = "Borrow MNT background allocation with rapid export and equal weight before full repression."
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    produce = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * (free + bound + paired) / (actb + aldh2 + 1 * U),
                   publish_total=True)


fog, site, bound, paired, silent = nuclear = tuple(cell.stock(nucleus, k, U) for k in (
    "free_zfpm1", "gata2_site", "gata2_gata1", "gata2_gata1_fog1", "gata2_gata1_fog1_nurd",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "gata2_" + k, U) for k in (
    "mrna", "inactive", "ribosomes",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
parts: tuple[Component, ...] = (
    pt.synthesis(fog, 0 * U / T, source="Optional nuclear erythroid FOG1 supply."),
    pt.degradation(fog, 0.1 / T, source="Match free GATA2 10 T lifetime."),
    PromoterBinding(free=gata1, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("gata2_gata1_site"),
    FogContact(reader=fog, free=bound, bound=paired).named("gata2_fog1"),
    FogContact(reader=assembled, free=paired, bound=silent).named("gata2_nurd"),
    Deacetylation(catalyst=silent, substrate=acetylated, recovered=unmarked).named("gata2_nurd_erase"),
    GataTwoOutput(free=site, bound=bound, paired=paired, productive=ac.productive,
                  actb=tx.actb_available, aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gata2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=plain).named("translate_gata2"),
    *(RemodelerAccess(pool=s).named(f"zfpm1_access_{i}") for i, s in enumerate((fog, bound, paired))),
)
