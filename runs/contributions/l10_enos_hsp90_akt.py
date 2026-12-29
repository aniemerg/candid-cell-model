"""R-HSA-202137. HSP90 scaffolds active AKT1 on coupled eNOS dimers.

With KLF2-driven NOS3, an HSP90AA1 dimer supply and an active AKT1
pulse, compare free AKT1 seen by its other clients, empty HSP90 dimers
left for FKBP8 loading, and the NOS3 dimers left for NOSTRIN, NOSIP and
disassembly. AKT1 joins only the HSP90-bound dimer. Active AKT1 is the
scarce partner in the pulse and is the one expected to run short.
Both complexes keep making NO. Each scaffolded complex holds one coupled
NOS3 dimer with its two BH4 and one HSP90 dimer. The ternary complex
adds one AKT1. Ser1177 phosphorylation (R-HSA-202111) is not included.
The ternary complex is its substrate form. Implemented and parse-checked
only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_nos1 as nos
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l07_klf2 import EndothelialSynthase, active as dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fkbp8 import empty as hsp90
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Hsp90Scaffold(SkaPairing):
    source = (
        "P29474 with P07900. Fontana et al. 2002 Circ Res 90:866 (PMID "
        "11988487): the hsp90 M region binds the eNOS amino terminus. "
        "Assume one HSP90 dimer per coupled eNOS dimer. Borrow the "
        "NOSTRIN route 1/(U T) encounter and 0.5/T escape. No measured "
        "affinity is used. Nucleotide state of HSP90 is not resolved. "
        "Bound dimers neither dissociate into chains nor enter the "
        "CAV1 or NOSIP routes."
    )


class AktRecruitment(SkaPairing):
    source = (
        "Reactome R-HSA-202137, P31749. Takahashi and Mendelsohn 2003 "
        "J Biol Chem 278:30821 (PMID 12799359), purified proteins: Akt "
        "was absent from the eNOS complex without HSP90 and present "
        "with it, and geldanamycin blocked recruitment. So AKT1 joins "
        "only the HSP90-bound dimer. Inactive Akt also bound, but the "
        "cell holds only the active T308 S473 pool. Assume one AKT1 per "
        "complex, 1/(U T) encounter and 0.5/T escape as above. Bound "
        "AKT1 is withheld from its other clients and from the free "
        "pool loss in l04_brf1_akt."
    )


class ScaffoldedSynthase(EndothelialSynthase):
    source = (
        "PMID 12799359: HSP90 facilitated CaM binding to eNOS with or "
        "without Akt and raised activity at low calcium. Keep the "
        "l07_klf2 chemistry and limiting turnover. Assumed: a 0.5 U "
        "calcium midpoint in place of 1 U to carry the direction of "
        "that effect. The magnitude is not from the paper."
    )


scaffolded = cell.stock(cytosol, "nos3_coupled_dimer_hsp90", U)
ternary = cell.stock(cytosol, "nos3_coupled_dimer_hsp90_akt1", U)
parts: tuple[Component, ...] = (
    Hsp90Scaffold(first=dimer, second=hsp90, pair=scaffolded).named("l10_nos3_hsp90_scaffold"),
    AktRecruitment(first=scaffolded, second=akt, pair=ternary).named("l10_nos3_hsp90_akt1_recruitment"),
    *(ScaffoldedSynthase(enzyme=held, ca=nos.calcium, arg=nos.arginine, cit=nos.citrulline,
                         reduced=nos.nadph, oxidized=nos.nadp, o2=nos.oxygen,
                         product=nos.nitric_oxide, half=0.5 * U).named(label)
      for held, label in ((scaffolded, "l10_nos3_hsp90_synthase"),
                          (ternary, "l10_nos3_hsp90_akt1_synthase"))),
    Access(pool=scaffolded).named("l10_nos3_hsp90_access"),
    Access(pool=ternary).named("l10_nos3_hsp90_akt1_access"),
)
start: dict[Stock, Quantity] = {scaffolded: 0 * U, ternary: 0 * U}
