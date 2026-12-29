"""Exchange GBAF partners for a muscle ARID1A–DPF3 set.

CPX-1222 and CPX-4207 share P51532 and O96019. Repartition their
SMARCA4–ACTL6A units together. Do not consume a second free ACTL6A from
the optional progenitor cohort. Assume replacement of the buffered
GBAF-specific complement via disassembly and reassembly. One paired
unit and one tissue-specific set are illustrative, since (0) counts
remain unresolved. Only GBAF is supplied and degraded by l07_pbaf.

PMID 18765789, muscle BAF membership and DPF3 acetylated peptide binding,
motivates the same reader dependence as l07_dpf3. Give 0.5 U ARID1A
partner sets in the muscle context. The committed pool then competes
with GBAF for cores and uses common ATP and chromatin for opening.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_h4, l07_pbaf as baf, l07_saga
from runs.contributions.l07_dpf3 import MuscleOpening
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus

complement = cell.stock(nucleus, "dpf3b_arid1a_muscle_partners", U)
active = cell.stock(nucleus, "muscle_smarca4_arid1a", U)
start: dict[Stock, Quantity] = {complement: 0 * U, active: 0 * U}
assembly = baf.CoreAllocation(
    baseline=baf.gbaf, partners=complement, specialized=active,
).named("muscle_core_1222")
opening = MuscleOpening(
    enzyme=active, k9=l07_saga.k9_ac, k16=l07_h4.h4k16_ac, closed=ac.closed,
    opened=ac.opened, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
).named("muscle_opening_1222")
parts: tuple[Component, ...] = (assembly, opening)
