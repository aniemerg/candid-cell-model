"""Q99541 PLIN2. Choline kinase alpha on the droplet phosphorylates
the PLIN2 coat, the coat leaves, and the stored lipid is exposed.

PMID 34077757 (Liu et al., Mol Cell 2021, 81:2722; human tumor cell
lines): on glucose deprivation CHKalpha2 binds lipid droplets after
AMPK-dependent phosphorylation at Ser279 and then KAT5-dependent
acetylation at Lys247. There it acts as a protein kinase on PLIN2
Tyr232 and PLIN3 Tyr251. The phosphorylated perilipins leave the
droplet and are degraded by Hsc70-mediated autophagy, and lipolysis
and fatty acid oxidation rise. Only the mechanism is used. The tumor
growth findings of that study are not.

Already in the cell: l04_plin2_ppara makes PLIN2 and coats droplet
triacylglycerol, l09_plin2 removes the coat by HSPA8 recognition on
the droplet with an AMPK-dependent mark, and l05_pnpla2 hydrolyzes
accessible lipid. Step added: a second, kinase-driven exit.
  1. Active AMPK (l10_alpha2) marks choline kinase alpha
     (l01_gpcpd1), acetyl-CoA is spent to acetylate it, and the
     doubly marked enzyme sits on the droplet.
  2. Droplet CHKA transfers one phosphate from ATP to coated PLIN2.
     The coat unit leaves: one lipid equivalent returns to the
     accessible pool of l05_pnpla2 and one soluble phospho-PLIN2 is
     released.
  3. Released phospho-PLIN2 is taken by recruitable HSPA8 into the
     soluble chaperone complex of l09_plin2 and on to LAMP2A, or
     loses the mark and returns to free PLIN2.
Second mechanisms: PNPLA2 sees more accessible lipid, so palmitate
release and ACSL1 activation rise with AMPK; CHKA on the droplet is
withdrawn from choline phosphorylation; HSPA8 and LAMP2A docking
sets are shared with other CMA clients. With a covered lipid cohort
supplied, raise active AMPK and compare accessible lipid, palmitate,
phosphocholine formation and LAMP2A-docked PLIN2, with and without
CHKA. Lipid is conserved over accessible + covered states. PLIN2 is
conserved over coat, released, chaperone-bound and free forms. One
ATP per phosphate, one acetyl-CoA per acetyl group, phosphate and
acetate returned on reset.

Absorbed or unresolved: the CHKA pool is not split into isoforms and
alpha2 is taken as the whole pool. KAT5 is permissive and is not
drawn from the nuclear NuA4 stock. The Tyr232 phospho-form joins the
same soluble chaperone-bound pool as the AMPK-dependent form of
l09_plin2. PLIN3 Tyr251 is left out, not set to zero. Hepatocyte
PLIN2 is 1.07e5 copies per cell (PMID 35579278, EV2 Tab3 row 8407)
with half-lives of 23.2 and 25.4 h (PMID 29449567, Data 2 row 7276);
both are of record and neither sets U or T here. Rates are borrowed
or assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_lamp2a as cma
from runs.contributions.l01_gpcpd1 import chka
from runs.contributions.l01_naa80 import coa, donor as acetyl_coa
from runs.contributions.l04_plin2_ppara import plin2 as free_plin2
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l09_plin2 import covered, soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_alpha2 import active as ampk
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DropletKinaseSwitch(Component):
    source = (
        "PMID 34077757 for the order Ser279 then Lys247 then droplet "
        "binding. Assume 1/(U² T) AMPK transfer at unit kinase and "
        "ATP, 1/(U T) acetylation at unit acetyl-CoA with KAT5 "
        "permissive, and 2 T lifetimes of both marked states under "
        "buffered phosphatase and deacetylase. AMPK is read and "
        "retained."
    )
    ampk: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    acetylation = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=priming * ampk * free * atp,
                  per_cycle=[move(1, free, primed), move(1, atp, adp)])
    unprime = cycle(rate=reset * primed, per_cycle=[move(1, primed, free), form(1, pi)])
    settle = cycle(rate=acetylation * primed * donor,
                   per_cycle=[move(1, primed, bound), move(1, donor, coa)], publish_extent=True)
    leave = cycle(rate=reset * bound,
                  per_cycle=[move(1, bound, free), form(1, pi), form(1, acetate)])


class CoatRelease(Component):
    source = (
        "PMID 34077757, PLIN2 Tyr232. Assume 1/(U² T) transfer at "
        "unit droplet kinase and ATP in the dilute regime and "
        "immediate departure of the marked coat unit, which exposes "
        "its one lipid equivalent as in l09_plin2. The kinase is "
        "retained."
    )
    kinase: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    strip = cycle(rate=activity * kinase * coated * atp,
                  per_cycle=[spend(1, coated), form(1, exposed), form(1, released), move(1, atp, adp)],
                  publish_extent=True)


class ReleasedCoatFate(Component):
    source = (
        "PMID 34077757 for Hsc70-mediated autophagy of the released "
        "protein. Borrow the 0.2/(U T) HSPA8 recognition of "
        "l09_plin2. Assume a 2 T mark lifetime, after which the "
        "protein is free PLIN2 again and can coat or be lost."
    )
    released: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    chaperoned: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.2 / (U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    recognize = cycle(rate=capture * released * carrier,
                      per_cycle=[move(1, released, chaperoned), spend(1, carrier)],
                      publish_extent=True)
    recover = cycle(rate=reset * released, per_cycle=[move(1, released, free), form(1, pi)])


primed = cell.stock(cytosol, "chka_ps279", U)
bound = cell.stock(cytosol, "droplet_chka_ps279_ack247", U)
released = cell.stock(cytosol, "soluble_plin2_py232", U)
parts: tuple[Component, ...] = (
    DropletKinaseSwitch(ampk=ampk, free=chka, primed=primed, bound=bound, atp=atp_c, adp=adp_c,
                        donor=acetyl_coa, coa=coa, pi=phosphate_c,
                        acetate=acetate).named("l05_chka_droplet_switch"),
    CoatRelease(kinase=bound, coated=covered, exposed=tag, released=released, atp=atp_c,
                adp=adp_c).named("l05_chka_plin2_coat_release"),
    ReleasedCoatFate(released=released, carrier=cma.hspa8, chaperoned=soluble, free=free_plin2,
                     pi=phosphate_c).named("l05_plin2_py232_fate"),
    # Reset and acetylation draw on primed CHKA; HSPA8 capture and mark loss on released PLIN2.
    Access(pool=primed).named("l05_chka_ps279_access"),
    Access(pool=released).named("l05_plin2_py232_access"),
)
start: dict[Stock, Quantity] = {primed: 0 * U, bound: 0 * U, released: 0 * U}
