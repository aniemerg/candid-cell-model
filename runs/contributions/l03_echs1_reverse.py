"""RH-45584. ECHS1 can take the C4 hydroxyacyl ester back to crotonyl-CoA.

UniProtKB 2026_04 for ECHS1 P30084 lists RHEA:45584, 3-hydroxybutanoyl-CoA
= (2E)-butenoyl-CoA + H2O, in the matrix, with PMID 26251176. The
hydratase step in l03_acaa2 runs the other way only: crotonyl-CoA from
ACADS is hydrated to the (3S) ester and HADH oxidizes it to
acetoacetyl-CoA. The ester had no way back, so a C4 unit that entered
while NAD was short simply waited there.

Here the same ECHS1 sites dehydrate the ester back to crotonyl-CoA.
Another component sees the C4 pool equilibrate instead of filling:
HADH oxidation and this return compete for the ester, so when NAD or
HADH is short more C4 goes back to crotonyl-CoA, which ACADS and the
ETF route of l10_etf see, and less acetoacetyl-CoA reaches ACAT1,
HMGCS2 and the ketone-body steps of l10_oxct2. The water released
stays buffered, as in the forward step.

Rate. The Rhea entry and the UniProt annotation give the reaction and
its compartment, not a rate or an equilibrium constant, and this file
takes none from the literature. The reverse coefficient is assumed at
a tenth of the forward 1/(U T) hydration of l03_acaa2, which keeps the
hydrated ester as the favored form, as expected for an enoyl-CoA
hydratase, without claiming a measured equilibrium. Raise it to the
forward value for the equal-rate comparison.

Enzyme and chains are conserved: ECHS1 is read and retained, and each
event moves one C4 unit back to the enoyl pool. Both pools start empty
in l03_acaa2, so the default cell is unchanged. The (3R) ester and the
stereochemistry of the Rhea entry, which leaves the centre unresolved,
are not distinguished here. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_acaa2 import c4, crotonyl
from runs.contributions.l10_hsd17b10 import echs1


class ShortChainDehydration(Component):
    source = (
        "RHEA:45584 through UniProt P30084, with PMID 26251176 for the "
        "human enzyme; no rate taken. Assumed 0.1/(U T), a tenth of the "
        "forward hydration slope of l03_acaa2, at unit enzyme and ester. "
        "Water buffered. The enzyme is read and retained."
    )
    hydratase: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    dehydration = parameter(0.1 / (U * T), nonnegative=True)
    dehydrate = flow(source=hydroxy, target=enoyl,
                     rate=dehydration * hydratase * hydroxy, publish_total=True)


parts: tuple[Component, ...] = (
    ShortChainDehydration(hydratase=echs1, hydroxy=c4,
                          enoyl=crotonyl).named("l03b_echs1_c4_dehydration"),
)
# Both C4 pools keep their policies with their owner in l03_acaa2.
# Illustrative: with crotonyl-CoA supplied, lower NAD or HADH and
# compare the ester, crotonyl-CoA and acetoacetyl-CoA.
start: dict[Stock, Quantity] = {}
