"""PRRG4 is a third claim on the same GGCX and the same reduced vitamin K.

UPM-Q9BZD6 asks how the carboxylated form of PRRG4 changes complex
assembly, free-partner availability or substrate binding, and what uses
it. This file answers the free-partner availability part, which is the
one the evidence supports without inventing a binding partner.

Source and what it supports. UniProtKB 2026_04 Q9BZD6 lists carboxylation
as a PTM of PRRG4 with PMID 23873930, and gives the endoplasmic
reticulum-Golgi intermediate compartment membrane as its location. The
responsible process is not in doubt: gamma-glutamyl carboxylase (GGCX)
converts Glu to 4-carboxyglutamate in the ER lumen using reduced vitamin
K (hydroquinone), CO2 and O2, releasing vitamin K 2,3-epoxide, which
VKORC1/VKORC1L1 must reduce again. That chemistry, the enzyme and the
vitamin cycle are already in this cell, so no new arm is built here: the
enzyme, donor, gas, oxidant and epoxide stocks come from l11_f7_export
and the vitamin is recycled through l02_vkorc1l1.

What changes for another component. Reduced ER vitamin K is a shared,
policy-governed pool: factor VII carboxylation in l11_f7_export and
matrix Gla protein in l02_mgp already compete for it and for GGCX
itself. Adding PRRG4 as a third acceptor lowers the hydroquinone and
the enzyme occupancy available to those two and raises the epoxide that
VKORC1L1 has to turn over, so a PRRG4 cohort is visible to the hepatic
factor and cartilage routes without any direct link between them. The
carboxylated chain then leaves the ER through the same COPII budding
l02_mgp uses for MGP and stops at the ERGIC, the location the entry
gives; no surface or secreted pool is asserted.

What is deliberately not asserted. The entry does not name what the
carboxylated Gla domain of PRRG4 binds, and PRRG4's cytoplasmic
proline-rich tail and its reported partners are not resolvable from the
PTM annotation alone, so no complex assembly step is written for the
modified form and no partner stock is declared. The claim's "what uses
the complex" is therefore answered only as far as the evidence reaches:
the modified chain is export-competent, and the material it consumes is
taken from partners that other components depend on. A later author with
a sourced partner can add the binding step on top of `ready` without
touching anything here.

Stoichiometry, and the main replaceable number. Human PRRG4's Gla domain
is annotated as carboxylated but the number of Gla residues is not given
in the entry, so unlike MGP, which l02_mgp completes with five vitamin
equivalents per chain from a counted five Gla positions, this file
charges one reduced vitamin K equivalent, one CO2 and one O2 per
completion event and says so: that is a deliberate lower bound on the
vitamin cost, not a site count, and it is the first thing to replace once
the positions are confirmed. Charging five without a count would
overstate the competition this change creates.

Rates and amounts. Borrowed: l02_mgp's processive GGCX turnover,
0.2/T at saturating substrate with unit midpoints for the chain, donor,
oxidant and carbon, and its assumption of rapid ER gas equilibration and
buffered water. Assumed: a 0.2 U luminal PRRG4 cohort, an illustrative
ER pulse rather than an abundance, since no copy number is supplied with
this claim, and the optional 0 U/T supply convention l02_mgp uses for
the same kind of cohort. Nothing here is measured beyond the existence
and chemistry of the modification.

Policies: none added. Reduced vitamin K keeps the single policy declared
in l02_mgp, COPII capacity its policy in l11_copii, and the ER gas and
oxidant pools whatever their owners give them, since l11_f7_export and
l02_mgp already spend both.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l11_f7_export import Budding, free, ggcx, gas, oxygen, reduced, epoxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class GlaDomainCarboxylation(Component):
    source = (
        "Q9BZD6 PTM carboxylation with PMID 23873930 (UniProtKB 2026_04), "
        "ERGIC membrane location. The reaction is GGCX's known chemistry: "
        "Glu to 4-carboxyglutamate using reduced vitamin K, CO2 and O2, "
        "releasing vitamin K 2,3-epoxide for VKORC1L1 to reduce. Measured: "
        "that PRRG4 is carboxylated and the enzyme chemistry. Borrowed: "
        "l02_mgp's 0.2/T processive turnover with unit midpoints and its "
        "rapid ER gas equilibration and buffered water assumptions. "
        "Assumed: one effective completion per chain charging one vitamin "
        "equivalent, one CO2 and one O2, an explicit lower bound because "
        "the entry gives no Gla position count for PRRG4, where MGP has "
        "five. The enzyme is read and retained; the chain is moved, not "
        "consumed."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    finish = cycle(
        rate=turnover * enzyme * chain / (1 * U + chain) * donor / (1 * U + donor)
        * oxidant / (1 * U + oxidant) * carbon / (1 * U + carbon),
        per_cycle=[move(1, chain, ready), move(1, donor, spent), spend(1, carbon),
                   spend(1, oxidant)],
        publish_extent=True,
    )


chain, ready, loaded, outbound, arrived = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_prrg4", "er_prrg4_gla", "copii_prrg4", "outbound_prrg4", "ergic_prrg4",
    )
)
parts: tuple[Component, ...] = (
    synthesis(chain, 0 * U / T, source="Optional luminal PRRG4 supply, off by default as in "
              "l02_mgp. The cohort is the declared 0.2 U pulse below."),
    GlaDomainCarboxylation(enzyme=ggcx, chain=chain, ready=ready, donor=reduced,
                           spent=epoxide, carbon=gas, oxidant=oxygen).named(
                               "l11b_prrg4_gla_carboxylation"),
    # Export stops at the ERGIC, the location the entry gives. Onward
    # trafficking and any surface pool are left to an author with a source.
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound,
            arrived=arrived).named("l11b_prrg4_export"),
)
start: dict[Stock, Quantity] = {s: (0.2 if s is chain else 0) * U for s in states}
