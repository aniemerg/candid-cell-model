"""Scaffolded AKT1 phosphorylates eNOS at Ser1177 and doubles its turnover.

Reactome R-HSA-9860792, endothelial cell under laminar shear. PMID
10376603: Akt phosphorylates eNOS at Ser1177, and inhibiting PI3K
and Akt or mutating the site prevents activation. PMID 10692402,
purified bovine S1179D enzyme: twofold faster NO production and two
to fourfold faster reductase flux, with no substantial change in the
calcium, calmodulin or arginine half points. PMID 11292821: PP2A
removes the Ser1177 phosphate.

Enzyme and form. The kinase is the active T308 S473 AKT1 pool of
l04_brf1_akt. Its substrate is the HSP90-scaffolded coupled NOS3
dimer that l10_enos_hsp90_akt assembles with AKT1 and left
unphosphorylated. After transfer AKT1 leaves and returns to its free
pool, so the kinase is retained and turns over on the scaffold.

What distinguishes the changed form. The marked dimer makes NO at
twice the limiting turnover, drawing arginine, NADPH and oxygen
faster and supplying more NO to its existing consumers. It stays on
HSP90 until PP2A clears it, so the mark also keeps HSP90 from FKBP8
and the dimer from NOSTRIN, NOSIP and disassembly a little longer.

With KLF2-driven NOS3, HSP90 and an AKT1 pulse, compare NO output
and free AKT1 with this transfer on and off. The dimer is free,
scaffolded, ternary or marked. Two ATP per dimer for its two chains
and two phosphates per removal. Implemented from the equations. No
run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_nos1 as nos
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l07_klf2 import EndothelialSynthase
from runs.contributions.l10_enos_hsp90_akt import scaffolded, ternary
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser1177Transfer(Component):
    source = (
        "R-HSA-9860792, PMID 10376603. Transfer inside the ternary "
        "complex, first order in complex and ATP. Assume 1/(U T), the "
        "encounter scale of l10_enos_hsp90_akt, so marking is not slower "
        "than recruitment. Both chains of the dimer are marked in one "
        "lumped event. PMID 11292821 for PP2A, lumped at an assumed "
        "0.25/T with no phosphatase stock debited. The marked dimer "
        "returns to the unmarked scaffolded form."
    )
    ternary: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * ternary * atp,
                 per_cycle=[spend(1, ternary), form(1, marked), form(1, kinase),
                            move(2, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, restored), form(2, phosphate)],
                  publish_extent=True)


class MarkedSynthase(EndothelialSynthase):
    source = (
        "PMID 10692402. Keep the l07_klf2 chemistry. Twice its limiting "
        "turnover, 1/(U U U T), from the measured twofold NO rate of the "
        "phosphomimetic bovine enzyme. Keep the 0.5 U calcium midpoint "
        "of the HSP90-bound dimer, since that study found no shift in "
        "the calcium half point. The greater calcium sensitivity "
        "reported in PMID 10376603 is not applied."
    )


marked = cell.stock(cytosol, "nos3_ps1177_dimer_hsp90", U)
# The ternary complex keeps its sharing policy in l10_enos_hsp90_akt.
parts: tuple[Component, ...] = (
    Ser1177Transfer(ternary=ternary, marked=marked, kinase=akt, restored=scaffolded,
                    atp=atp_c, adp=adp_c,
                    phosphate=phosphate_c).named("l10_nos3_s1177_transfer"),
    MarkedSynthase(enzyme=marked, ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline,
                   reduced=nos.nadph, oxidized=nos.nadp, o2=nos.oxygen,
                   product=nos.nitric_oxide, half=0.5 * U,
                   activity=1 / (U * U * U * T)).named("l10_nos3_s1177_synthase"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
