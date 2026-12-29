"""MAPK6 and MAPK4 shuttle into the nucleus and come back out on XPO1,
so the cytosolic pool that primes MK5 is set by exportin supply.

R-HSA-5687107 (Reactome human release 99, in R-HSA-5687128 MAPK6/MAPK4
signaling) is a BlackBoxEvent moving MAPK4 P31152 and MAPK6 Q16659 to the
nucleus, both as input and output. Its two references say what the event
title alone does not.

PMID 12915405 (Julien, Coulombe and Meloche, J Biol Chem
2003;278:42615-24; ERK3 localisation in fibroblasts and HEK cells):
ERK3 is constitutively present in both cytoplasm and nucleus; the
distribution does not change with common mitogenic or stress stimuli and
does not depend on the kinase's activity or phosphorylation; the
cytoplasmic share is produced by CRM1 (XPO1)-dependent nuclear export.
Leptomycin B gives nuclear accumulation, extra CRM1 drives cytoplasmic
relocalisation, CRM1 binds ERK3 in vitro, and over-expressed snurportin 1
-- which binds CRM1 with high affinity -- inhibits ERK3 export. Enforcing
either localisation blunts ERK3's cell cycle arrest, so the shuttling
itself is the point. PMID 16971392 (Aberg et al., J Biol Chem
2006;281:35499-510; HeLa and mouse fibroblasts) puts ERK4/MAPK4 in the
same place: it binds, phosphorylates and activates MK5, complex formation
relocalises MK5 from nucleus to cytoplasm, ERK4 is a stable protein, and
silencing ERK3 or ERK4 each removes about half of endogenous MK5 activity
while silencing both removes over 80%.

Which source and destination see opposing changes. The cytosolic
`available_mapk6` and `latent_erk4` pools that l01_mapk6 and l06_mapk4
already declare fall as the new nuclear pools rise, and the export route
puts them back. Because PAK3 priming and MK5 activation read the
cytosolic pools, nuclear residence is a direct subtraction from MK5
output: at matched PAK3 the HSPB1 Ser82 mark of l12_mk5 falls and more
ACTB stays in the HSPB1 buffer. That is the connection PMID 16971392
makes quantitative from the other side, where removing ERK3 or ERK4
halves MK5 activity.

What the recycled carrier does, and what limits the step. Export reuses
the existing CRM1 cycle rather than a parallel one: one `available_xpo1`
and one nuclear `ran_gtp` per cargo (l08_cby1, l05_xpot), RanBP2
stripping at the cytoplasmic face, and the carrier handed back as
`pore_xpo1_ran_gtp` to the hydrolysis and recycle steps l08_cby1 owns.
Exportin is therefore the limiting partner and it is contested: PHAX
snRNA export, snurportin 1 return (l04_snupn), MITF exit, ERF and the
60S and tRNA routes all draw on the same XPO1 and Ran-GTP. Raising
snurportin 1 lowers ERK3 export here for the same reason it does in PMID
12915405 -- the two cargoes compete for one receptor -- and the Ran-GTP
allocation policy that this change adds in l05_xpot, the owner's file, is
what keeps those simultaneous draws inside the pool.

Quantities. Measured: none. No abundance or half-life rows accompanied
this event, and PMID 12915405 reports the steady distribution
qualitatively, as signal present in both compartments, without a ratio,
so the resting nucleocytoplasmic split that entry and export produce here
is illustrative and not a prediction. Borrowed: the l08_cby1 cargo
transit and RanBP2 stripping rates and the l05_mitf_exit passage and
abort rates, reused through MitfExit itself; the 10 T effective MAPK6
lifetime of l01_mapk6 and the 20 T ERK4 lifetime of l06_mapk4, applied
unchanged to the nuclear forms, which matches PMID 16971392 finding ERK4
stable and ERK3 not. Assumed: the 0.5/T effective nuclear entry. It
absorbs an unidentified import route -- PMID 12915405 names no import
receptor and no NLS, and the event itself is a BlackBoxEvent -- so entry
is written as a first-order flow with the carrier, Ran and any adaptor
lumped into the coefficient, in contrast to the export step, where the
receptor is named and so is spent. Limiting case: only the unprimed
cohorts shuttle. PMID 12915405 found distribution independent of
phosphorylation, so the Ser189-marked and CDK1-stabilised forms should
shuttle too; holding them in the cytosol understates nuclear
sequestration when PAK3 is high and is a replaceable simplification.
Nuclear ERK3 and ERK4 have no substrate here: their nuclear action is
unknown in this model rather than zero, and the cell cycle arrest PMID
12915405 attributes to shuttling is not represented. Implemented without
execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_mapk6 as erk3, l06_mapk4 as erk4, l08_cby1 as pore
from runs.contributions.l05_mitf_exit import MitfExit
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class AtypicalMapkEntry(Component):
    source = (
        "R-HSA-5687107 is a BlackBoxEvent and PMID 12915405 names no "
        "import receptor, NLS, or stimulus dependence for ERK3; it "
        "reports constitutive presence in both compartments. Entry is "
        "therefore an effective first-order flow at an assumed 0.5/T, "
        "a 2 T mean cytosolic dwell, with the import carrier, its "
        "Ran-GTP and any adaptor absorbed into the coefficient. No "
        "material other than the kinase is accounted for on this leg, "
        "which is why export, where CRM1 is named and measured in "
        "vitro, spends a receptor and this step does not. Replace with "
        "a named importin and its own Ran debit when one is supported."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)


class AtypicalMapkExit(MitfExit):
    source = (
        "PMID 12915405: CRM1 binds ERK3 in vitro, leptomycin B blocks "
        "its export, extra CRM1 drives it, and snurportin 1 competes it "
        "away. Reuse the MITF exit scheme unchanged, so one XPO1 and "
        "one nuclear Ran-GTP are held per cargo, the ternary complex "
        "can abort with both returned, passage runs at 1.5/T and RanBP2 "
        "strips the cargo at the cytoplasmic face, handing XPO1:Ran to "
        "the hydrolysis and recycle steps l08_cby1 owns. One receptor "
        "per cargo: no ERK3 or ERK4 oligomer is claimed, and the "
        "nuclear export signal itself is unmapped in PMID 12915405."
    )


nuclear_erk3, erk3_bound = (cell.stock(nucleus, name, U) for name in
                            ("nuclear_mapk6", "xpo1_ran_mapk6"))
nuclear_erk4, erk4_bound = (cell.stock(nucleus, name, U) for name in
                            ("nuclear_erk4", "xpo1_ran_erk4"))
erk3_arrived = cell.stock(cytosol, "xpo1_ran_mapk6", U)
erk4_arrived = cell.stock(cytosol, "xpo1_ran_erk4", U)
states = (nuclear_erk3, erk3_bound, nuclear_erk4, erk4_bound, erk3_arrived, erk4_arrived)
parts: tuple[Component, ...] = (
    # Export capture and retirement both draw on each nuclear pool. The
    # cytosolic pools already carry their owners' policies: the share inside
    # Erk3Relay for available_mapk6 and latent_erk4_access in l06_mapk4.
    Access(pool=nuclear_erk3).named("l11b_nuclear_mapk6_access"),
    Access(pool=nuclear_erk4).named("l11b_nuclear_erk4_access"),
    AtypicalMapkEntry(outside=erk3.latent, inside=nuclear_erk3).named("l11b_mapk6_nuclear_entry"),
    AtypicalMapkEntry(outside=erk4.latent, inside=nuclear_erk4).named("l11b_erk4_nuclear_entry"),
    AtypicalMapkExit(cargo=nuclear_erk3, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk3_bound,
                     arrived=erk3_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                     outside=erk3.latent).named("l11b_mapk6_nuclear_export"),
    AtypicalMapkExit(cargo=nuclear_erk4, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk4_bound,
                     arrived=erk4_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                     outside=erk4.latent).named("l11b_erk4_nuclear_export"),
    degradation(nuclear_erk3, 0.1 / T, source=(
        "Apply the l01_mapk6 10 T effective MAPK6 lifetime (R-HSA-5687112) "
        "to the nuclear form unchanged. PMID 12915405 found localisation "
        "independent of activity but did not compare compartment-specific "
        "stability, so equal loss is assumed, not measured.")),
    degradation(nuclear_erk4, 0.05 / T, source=(
        "Apply the l06_mapk4 20 T ERK4 residence to the nuclear form. PMID "
        "16971392 reports ERK4 is a stable protein whose half-life is not "
        "changed by MK5, which supports the slower loss but not its value.")),
)
# Both nuclear pools and both transit complexes start empty: the kinases enter
# only from the conditional cytosolic pulses that l01_mapk6 and l06_mapk4 own.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
