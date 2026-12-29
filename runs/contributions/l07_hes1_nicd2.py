"""A NOTCH2 coactivator complex competes at the shared HES1 promoter.

R-HSA-2976716: the NOTCH2 coactivator complex binds the HES1 promoter.
Reactome lists MAML2, MAML3 and MAMLD1 as the complex's mastermind
members, with no stoichiometry, and cites PMID 11866432.

Measured, and it is a competition result. Shimizu 2002 (PMID 11866432,
Biochem Biophys Res Commun) made truncated intracellular domains of
Notch1, Notch2 and Notch3 and tested them on HES1 and HES5 luciferase
reporters. The activities of the three domains were markedly different
from one another and depended on which promoter was used; relative
activities between domains changed with the expression level of
RBP-J kappa; and the activities of the Notch1 and Notch3 domains were
reduced by coexpression of the Notch2 domain. So the measured signature
of this complex at HES1 is that it differs from the NOTCH1 complex and
that it takes away from it.

Why that signature needs no new assumption here. This cell already
holds the NICD1 arms: l07_maml2 assembles NICD1 with RBPJ and MAML2
and docks the ternary on the HES1 promoter of l04_hes5, l07_maml3 does
the same with MAML3 at a weaker productive weight, l05_notch3 owns the
released domain, the MAML1 pool and the FBXW7-eligible sink, and
l07_ptov1 owns the repressive RBPJ pool and the HES1 vacancy policy.
A NOTCH2 domain built from the same parts draws on the same RBPJ, the
same MAML2 and the same vacant HES1 promoter, so the reduction Shimizu
measured appears as competition for shared pools rather than as an
asserted inhibition, and the dependence on RBP-J kappa level follows
from RBPJ being a policy-allocated pool rather than a constant.

Model. One released NOTCH2 intracellular domain, optional and absent by
default, assembles with one repressive RBPJ and one free MAML2 into a
ternary, which docks on one vacant HES1 promoter and transcribes while
docked; the ternary expires to a NOTCH2-specific eligible sink,
returning RBPJ and MAML2. Only the MAML2 arm is built: MAML3 would
reuse the pool that l07_maml3 already competes for and MAMLD1 has no
stock, so both are unknown here, not zero.

The productive weight is the one real choice. Shimizu reports that the
NOTCH2 domain differs from the NOTCH1 domain on HES1 and lowers its
activity, but the abstract gives no ratio. Giving the NOTCH2 ternary
the MAML2 twofold weight would make it an equal activator and the
competition would merely redistribute output; giving it zero would
make it a pure dominant negative, which the reporter data do not say
either, since the NOTCH2 domain was itself active. So it takes the weak
increment of l07_maml3, 1.2 times the vacant promoter weight against
the 2 of the NICD1:MAML2 ternary: a weaker activator that still
subtracts from the stronger one by holding the promoter, the domain's
partners and its coactivator. That ratio is borrowed from an existing
weak-coactivator estimate in this cell and is replaceable; it is the
first number to revisit if the relative reporter activities are read.

Rates and amounts, borrowed from the NICD1 arms unchanged: 1/(U**2 T)
ternary assembly, 2 T until eligibility, 1/(U T) promoter contact with
2 T residence, and the 0.001 U HES1 promoter share of l04_hes5. The
domain's own loss borrows the 10 T unbound lifetime that l07_maml3 uses
for MAML3, and the eligible sink is cleared at the same rate, standing
for FBXW7-directed disposal without modelling the ligase; no NOTCH2
measurement sets any of these. Receptor cleavage is not modelled, so
the domain arrives as an effective supply, absent in the baseline, in
the same way l05_notch3 treats its own conditional input.

What another component sees. Each NOTCH2 ternary withdraws one RBPJ
from the PTOV1 repressor complexes at HES1 and HEY1 and from the NICD1
and NICD3 ternaries, one MAML2 from the NICD1 ternary of l07_maml2,
and one vacant HES1 promoter from the HES5 dimer occupancy of
l04_hes5, from HES1 self-repression and from the PTOV1 dock. The
output joins the one HES1 nuclear RNA pool, so the existing export,
decay and translation in l07_maml2 carry it on to free HES1, its dimer
and the negative autoregulation that returns promoters to repression,
with no second export or decay owner. Compare a NOTCH2 domain pulse
against none at matched NICD1, MAML2 and RBPJ, and follow HES1 RNA and
protein, the self-repressed fraction, and the RBPJ and MAML2 the NICD1
ternary loses. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_maml2 as m, l07_maml3 as weak
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Notch2Ternary(m.MamlSwitch):
    source = (
        "PMID 11866432: the NOTCH2 intracellular domain is active on "
        "HES1 and reduces the NOTCH1 and NOTCH3 response. Keep the "
        "NICD1 assembly rates of l07_maml2 unchanged, 1/(U**2 T) with "
        "2 T to eligibility, so the receptors differ only in their "
        "productive weight and in what they take from the shared pools."
    )


class Notch2HesContact(m.HesContact):
    source = (
        "PMID 11866432 for occupancy of this promoter. Keep the 1/(U T) "
        "contact and 2 T residence used for the NICD1 ternaries."
    )


class Notch2HesInduction(weak.WeakHesInduction):
    source = (
        "PMID 11866432 gives no ratio between the domains on HES1, only "
        "that they differ and that NOTCH2 lowers the others. Borrow the "
        "l07_maml3 weak increment, 1.2 against the 2 of the NICD1:MAML2 "
        "ternary: active, but weaker than what it displaces. Replaceable."
    )


domain, eligible, assembled, bound = (cell.stock(nucleus, key, U) for key in (
    "released_nicd2", "nicd2_fbxw7_eligible", "nicd2_rbpj_maml2", "hes1_nicd2_rbpj_maml2",
))
# The domain is drawn by assembly and by its loss, and the ternary by
# expiry and by promoter contact, so both get their one policy here.
# The eligible sink and the docked state are each drawn by one
# component. RBPJ and the vacant HES1 promoter keep their policies in
# l07_ptov1, free MAML2 its policy in l07_maml2, and HES1 RNA its
# export, decay and translation there too.
parts: tuple[Component, ...] = (
    pt.synthesis(domain, 0 * U / T,
                 source="Conditional released NOTCH2 intracellular domain. Receptor cleavage "
                        "is not modelled, as for the NICD1 input of l05_notch3."),
    pt.degradation(domain, 0.1 / T, source="Borrow the 10 T unbound lifetime of MAML3 in l07_maml3."),
    pt.degradation(eligible, 0.1 / T,
                   source="Clear the eligible sink at the same rate, standing for FBXW7-directed "
                          "disposal without modelling the ligase."),
    RemodelerAccess(pool=domain).named("released_nicd2_access"),
    RemodelerAccess(pool=assembled).named("nicd2_rbpj_maml2_access"),
    Notch2Ternary(domain=domain, factor=m.n.rbpj, partner=m.maml, assembled=assembled,
                  eligible=eligible).named("l07_nicd2_rbpj_maml2"),
    Notch2HesContact(scaffold=m.hes.empty, partner=assembled,
                     assembled=bound).named("l07_hes1_nicd2_maml2"),
    Notch2HesInduction(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                       actb=m.tx.actb_available, aldh2=m.tx.aldh2_available,
                       rna=m.hes.rna).named("l07_hes1_nicd2_output"),
)
# No NOTCH2 domain, ternary or occupancy at the start.
start: dict[Stock, Quantity] = {s: 0 * U for s in (domain, eligible, assembled, bound)}
