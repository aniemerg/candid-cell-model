"""R-HSA-349638. SR-BI-bound spherical HDL gives up ester and is taken apart.

PMID 12788804 (Rigotti 2003, review): SR-BI mediates selective
lipid uptake from HDL, a pathway that does not involve lysosomal
degradation of the lipoprotein, in steroidogenic cells and liver.
PMID 11561168 (Silver and Tall 2001, review): SR-BI mediates uptake
of HDL cholesterol and cholesteryl ester and the mechanism is
unclear. Reactome writes one concerted surface event that releases
pre-beta HDL, essentially lipid-poor apoA-I.

l11_scarb1 lets bound HDL exchange free cholesterol and leave
intact. Add the two missing outcomes of the bound state.

Selective uptake. HDL cholesteryl oleate of l10_cetp moves into the
ER-accessible cholesteryl oleate of l01_soat1 while a particle is
bound. CES1 hydrolysis and droplet partition in l11_ldah then act
on it, so HDL ester reaches ER cholesterol and free oleate without
a lysosome. CETP transfer to LDL draws the same HDL ester.

Disassembly. A bound particle is taken apart. The SR-BI site is
freed for HDL, oxidized LDL or apoC-III, and one lipid-poor apoA-I
returns to the outside acceptor pool of l04_apoa1_ppara, where
ABCA1 can lipidate it again. The depleted pools are bound HDL
particles and HDL ester.

HDL particles and their ester are independent amounts, as their
owners set them, so the two outcomes are not tied by a fixed ester
count per particle. Free cholesterol exchange stays in l11_scarb1.
Phospholipid and triacylglycerol uptake and any internalization
of the particle are not resolved.

Compare ER cholesterol, LDL-received ester and ABCA1 lipidation at
equal HDL with and without SR-BI sites. HDL particle totals now
add lipid-poor apoA-I formed here. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_soat1 import ester as er_ester
from runs.contributions.l04_apoa1_ppara import acceptor
from runs.contributions.l10_cetp import ester as hdl_ester
from runs.contributions.l11_scarb1 import bound, free


class BoundParticleFate(Component):
    source = (
        "PMID 12788804 and 11561168 for direction and the "
        "non-lysosomal route. No rate is transferred. Borrow the "
        "l10_cetp form, 1/T per occupied site with a 1 U ester "
        "midpoint. Assume disassembly at 0.1/T, one tenth of intact "
        "release in l11_scarb1, so most particles leave whole. Assume "
        "one lipid-poor apoA-I equivalent per particle taken apart; "
        "further apoA-I copies on a spherical particle are not "
        "counted. Plasma membrane transit of ester is lumped. SR-BI "
        "is retained."
    )
    occupied: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    uptake = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    disassembly = parameter(0.1 / T, nonnegative=True)
    selective = flow(source=donor, target=delivered,
                     rate=uptake * occupied * donor / (half + donor), publish_total=True)
    take_apart = cycle(rate=disassembly * occupied,
                       per_cycle=[move(1, occupied, vacant), form(1, remnant)],
                       publish_extent=True)


parts: tuple[Component, ...] = (
    BoundParticleFate(occupied=bound, vacant=free, donor=hdl_ester, delivered=er_ester,
                      remnant=acceptor).named("l08_scarb1_hdl_disassembly"),
)
start: dict[Stock, Quantity] = {}
