"""R-HSA-3215448. Human SWI/SNF-associated PRMT5 can write H3R8.

PMID 15485929 supports association with BRG1 and BRM assemblies and
activity on H3R8 and H4R3. Select ARID1A-DPF2 assemblies and an H3
context. Treat one PRMT5-WDR77 subunit equivalent as the functional
contact per motor. No inference of physical octamer ratio.

A recruited motor is unavailable for opening during writing. Compare
equal active motor with and without scaffold. Less free scaffold remains
for CDK4. Retain both across transfers and return both on dissociation.
No extra ATP debit for association.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_cbaf_brm as brm, l07_cbaf_motor as brg
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_h3r8 import R8Writing, scaffold, bare, mono, symmetric, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BafContact(BAF45Binding):
    source = "Assume CDK4-like encounter at 1/(U T) and 2 T residence."


class AssociatedTransfer(R8Writing):
    source = "Assume association enables the CDK4-primed 0.25/(U² T) rate without kinase capture."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bare).named("h3r8_unmodified_access"),
    RemodelerAccess(pool=mono).named("h3r8_mono_access"),
)
for name, motor in (("brg1_prmt5", brg.active["a"]), ("brm_prmt5", brm.active["a"])):
    writer = cell.stock(nucleus, name + "_arid1a_dpf2", U)
    start[writer] = 0 * U
    parts += (
        RemodelerAccess(pool=motor).named(name + "_motor_access"),
        BafContact(scaffold=scaffold, partner=motor, assembled=writer).named(name + "_association"),
        AssociatedTransfer(enzyme=writer, donor=sam, spent=sah, substrate=bare,
                           product=mono).named(name + "_first"),
        AssociatedTransfer(enzyme=writer, donor=sam, spent=sah, substrate=mono,
                           product=symmetric).named(name + "_second"),
    )
