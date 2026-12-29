"""SREBP1-dependent ELOVL6 expression supplies the palmitoyl elongase.

R-HSA-1655835 infers SREBP control of ELOVL6 from mouse. PMID
18226595 (mouse Elovl-6 5' flank, reporter in HepG2 cells, EMSA and
liver ChIP, borrowed) found a proximal SRE-1 and a distal SRE-2,
higher SREBP affinity at SRE-1, and hepatic SREBP-1c on the
promoter in vivo. Its authors conclude primary control by 1c, so
the pooled mature SREBP1 stock is the factor here. SREBP2 is named
by Reactome but its occupancy is unknown and left out, not zero. No
NF-Y or Sp1 partner is reported. The event's own reference, PMID
20937905, concerns elongase substrate choice, not expression.

Assume ordered loading, SRE-1 then SRE-2, one dimer each. EMSA gives
rank only, so the distal residence of 1 T against 2 T is assumed.
Either occupied state is taken as equally productive. The second
dimer then extends occupancy without adding output. Borrow LDLR
capture rates, the DHCR7 template scale and common message decay.

Compare mature SREBP1 at fixed palmitoyl-CoA and malonyl-CoA. The
message is translated on shared ribosomes into the existing ER
ELOVL6 cohort, which had no source. Follow malonyl-CoA shared with
FASN, palmitoyl-CoA shared with carnitine loading, and the C18 keto
product passed to HSD17B12. One protein per completed translation
and two or four mature chains per occupied template. Loss stays in
l05_elovl6. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_elovl6 import active as enzyme
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding, active as factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Elovl6Output(MNTTemplate):
    source = "PMID 18226595 for direction only. Borrow the small Pol II completion share and rapid export."


site, single, double = (
    cell.stock(nucleus, key, U) for key in ("elovl6_sre", "elovl6_srebp1_single", "elovl6_srebp1_double")
)
message, inactive, engaged = (
    cell.stock(cytosol, "elovl6_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
parts: tuple[Component, ...] = (
    LdlrBinding(factor=factor, site=site, bound=single).named("l07_elovl6_sre1_contact"),
    RemodelerAccess(pool=single).named("l07_elovl6_single_access"),
    LdlrBinding(factor=factor, site=single, bound=double, off=1 / T).named("l07_elovl6_sre2_contact"),
    *(Elovl6Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=state, message=message).named("l07_elovl6_" + label + "_output")
      for label, state in (("single", single), ("double", double))),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_elovl6_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=enzyme).named("l07_translate_elovl6"),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, **{s: 0 * U for s in (single, double, message, inactive, engaged)},
}
