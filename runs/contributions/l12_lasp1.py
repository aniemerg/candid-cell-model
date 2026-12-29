"""PMID 12571245, human LASP1 Ser146 phosphorylation by PKA and
reduced F-actin binding of a phosphomimetic. Transfer direction only.
Compare accessible polymer for capping during equal cAMP pulses with
different RI beta abundance. Count one actin each in both contacts
and one transferred phosphate each in marked and weaker. Finite
pulse before reset or renewal. Hepatocyte half-lives (PMID 29449567)
cannot determine rates without a mapping from hours to T.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l03_pkig import PLNPhosphorylation, active, atp_c, adp_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ser146(PLNPhosphorylation):
    source = "Borrow PLN PKA scale 0.25/(U² T), free LASP1 only. One ATP per transfer."


class ActinContact(BAF45Binding):
    source = (
        "PMID 12432067 supports nonmuscle filament association. Use "
        "one effective polymer contact per LASP1, 1/(U T) capture and "
        "assumed 0.5/T release doubled after phosphorylation."
    )


plain, marked, bound, weaker = states = tuple(
    cell.stock(cytosol, "lasp1_" + name, U) for name in
    ("free", "ps146", "actb", "ps146_actb")
)
parts: tuple[Component, ...] = (
    Ser146(enzyme=active, substrate=plain, modified=marked, atp=atp_c, adp=adp_c),
    ActinContact(scaffold=filament, partner=plain, assembled=bound).named("lasp1_contact"),
    ActinContact(scaffold=filament, partner=marked, assembled=weaker,
                 release=1 / T).named("ps146_lasp1_contact"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
