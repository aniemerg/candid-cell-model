"""Q15596. Hepatic RORA-NCOA2 input to G6PC1.

PMID 26455881, HepG2 promoter recruitment and coactivation, supports
a proximal RORA response with SRC-2. Track untagged SRC-2 alone as
competent in this pulse, without inferring an effect of SUMO on RORA.
Use a distinct RORE, with transcription subject to the same fraction
of NuRD exclusion as basal delivery. Leave l11_g6pc1 effective supply
at zero for explicit synthesis. If used it represents residual basal
expression only. Rapid processing and ER membrane insertion assumed.

At matched RORA and 0.001 U RORE compare G6PC1 message, ER G6P
hydrolysis and lumenal phosphate with and without AR sequestration of
NCOA2. Count RORA at both occupied sites and NCOA2 only in the final
state. The preexisting enzyme loss applies after ribosome completion.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_g6pc_tcf19 as basal, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite, CptPartner, rora
from runs.contributions.l07_ncoa2 import states as src2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_g6pc1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RoraOutput(MNTTemplate):
    source = "Assume CPT1A-like positive locus weight per coactivated hepatic RORE."


site, primed, bound = nuclear = tuple(cell.stock(nucleus, "g6pc1_" + key, U)
                                      for key in ("rore", "rora", "rora_ncoa2"))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "g6pc1_" + key, U)
                                     for key in ("message", "inactive", "ribosomes"))
output = RoraOutput(productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, available=bound, message=message)
parts: tuple[Component, ...] = (
    CptSite(free=rora, vacant=site, bound=primed, opened=ac.opened, closed=ac.closed).named("g6pc1_rora"),
    CptPartner(available=src2[0], complex_site=primed, recruited=bound).named("g6pc1_src2"),
    RemodelerAccess(pool=src2[0]).named("g6pc1_src2_access"),
    RemodelerAccess(pool=primed).named("g6pc1_rora_access"),
    output,
    basal.G6pcSupply(supply=output.transcribe, free=basal.vacant, occupied=basal.held,
                     blocked=basal.bound).named("g6pc1_rore_exclusion"),
    tr.MessageDecay(message=message, inactive=inactive).named("g6pc1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=active).named("translate_g6pc1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
