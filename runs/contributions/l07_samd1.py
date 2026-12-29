"""Q6SPF0. PMID 33980486 supports unmethylated CpG recognition by
SAMD1 and association with KDM1A. Select an RCOR1-KDM1A-HDAC2
unit as a provisional partner from the existing nuclear pool.
Treat one available SAMD1 binding unit as competent independently
of its unresolved oligomeric state. Do not infer H3K4me3 reading,
trimethyl removal or activation of an additional HDAC route.

At fixed unmodified dyads compare SAMD1 binding units. Occupancy
limits access by DNMT3A/B and KDM2A. CoREST recruitment can limit
the ETO2-alternative repression of EPB42 by TAL1-associated LSD1.
Both states hold one dyad and one SAMD1 unit. Only the final state
holds one CoREST and retains its existing K4me1/2 demethylation.
No change in specificity or locus-resolved methyl claims.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_lsd1 as lsd
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dnmt3b import empty
from runs.nuclear_inventory import cell, nucleus


class SamdContact(NucleosomeContact):
    source = "Assume KDM2A 1/(U T) contact and 2 T residence for both steps. Closed SAMD1 pulse."


factor, bound, recruited = (
    cell.stock(nucleus, key, U) for key in ("samd1_binding_units", "cpg_samd1", "cpg_samd1_corest")
)
parts: tuple[Component, ...] = (
    SamdContact(reader=factor, free=empty, bound=bound).named("samd1_cpg"),
    RemodelerAccess(pool=bound).named("samd1_docked_access"),
    SamdContact(reader=lsd.corest, free=bound, bound=recruited).named("samd1_corest"),
    lsd.K4Oxidation(active=recruited, zero=lsd.me0, mono=lsd.me1, di=lsd.me2,
                    carbon=lsd.released, oxidant=lsd.peroxide).named("samd1_corest_k4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, bound, recruited)}
