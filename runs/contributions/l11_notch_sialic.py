"""ST3GAL3 caps the galactose on Golgi NOTCH1 with sialic acid.

With an ST3GAL3 pulse vary Golgi CMP-Neu5Ac and compare the four
NOTCH1 EGF12 glycoforms reaching furin and the surface, and donor left
for the type 1 and type 2 glycopeptide ends. Each transfer uses one
CMP-Neu5Ac and returns one Golgi CMP. Without ST3GAL3 nothing changes.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_notch_fringe import galactosylated, sialylated
from runs.contributions.l03_dystroglycan import cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_st3gal3 import active


class NotchSialylation(CoreM3Step):
    source = (
        "R-HSA-1912378 Q11203 on P46531, alternatives ST3GAL4 and "
        "ST3GAL6 in the catalyst set not used. PMID 10935626 the "
        "O-fucose tetrasaccharide on Notch1 EGF repeats ends in sialic "
        "acid alpha2,3 to galactose, PMID 11530204 event reference. "
        "Only the galactose-extended form is an acceptor, one reporter "
        "site per receptor. Borrow the 1/(U² T) dilute transfer of the "
        "Fringe step. Transfer competes with furin for the acceptor, a "
        "rate stand-in for Golgi order. No effect of the cap on ligand "
        "capture is assigned, the DLL1 scale stays that of the GlcNAc "
        "form. ST3GAL3 supply and loss stay in l11_st3gal3. Buffer H+."
    )


parts: tuple[Component, ...] = (
    NotchSialylation(active=active, site=galactosylated, donor=donor, product=sialylated,
                     released=cmp).named("l11b_notch1_st3gal3"),
)
start: dict[Stock, Quantity] = {}
