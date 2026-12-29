"""RUNX3 on the NOTCH1 coactivator complex silences the HES1 template.

R-HSA-8878237, with R-HSA-8878220 for the contact and R-HSA-8878243
for the outcome. PMID 19800882 (SMMC7721 hepatocellular carcinoma
cells; co-immunoprecipitation, GST pull-down, ChIP, EMSA, reporter)
found RUNX3 binding the NOTCH1 intracellular domain, a nuclear
complex with RBP-J, recruitment to the RBP-J motif of the HES-1
promoter, and lower HES-1 expression with NICD1 and RBP-J levels
unchanged. Follow the Reactome order: RUNX3 joins a free ternary,
then the joint complex takes the template.

Use the existing MAML1, MAML2 and MAML3 ternaries with equal
borrowed rates. MAMLD1 has no stock and is unknown, not zero. Assume
one RUNX3 per ternary. A template held by the joint complex is
given no output. Whether basal output persists there is unknown.
A held ternary does not expire to the FBXW7-eligible form until
RUNX3 leaves, which is an assumption of this bookkeeping.

Compare a nuclear RUNX3 pulse with none at fixed released NICD1.
Free RUNX3 starts absent and is also taken by MDM2 in l09_runx3,
so MDM2 relieves the block. Follow productive ternary left for
HES1 and NOTCH3, nuclear HES1 RNA, HES1 chains and self-occupied
promoters, and vacant sites left for HES5, PTOV1 and BEND6. Count
each joint complex once in RUNX3, NICD1, RBPJ and its MAML, and
the bound form once in HES1 promoter totals. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_notch3 as n, l07_maml2 as two, l07_maml3 as three
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx3 import client as runx3
from runs.nuclear_inventory import cell, nucleus


class Runx3Join(two.HesContact):
    source = (
        "PMID 19800882 pull-down and co-immunoprecipitation. Assume one RUNX3 "
        "per ternary, 1/(U T) encounter and 2 T residence. No measured affinity."
    )


class SilentHesContact(two.HesContact):
    source = (
        "PMID 19800882 ChIP and EMSA at the RBP-J motif. Borrow the ternary "
        "contact rates. Leaving returns the joint complex and a vacant promoter."
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, ternary in (("maml1", n.complexed), ("maml2", two.assembled), ("maml3", three.assembled)):
    held = cell.stock(nucleus, "runx3_nicd1_rbpj_" + label, U)
    silent = cell.stock(nucleus, "hes1_runx3_nicd1_rbpj_" + label, U)
    start.update({held: 0 * U, silent: 0 * U})
    parts += (
        Runx3Join(scaffold=ternary, partner=runx3, assembled=held).named("l07_runx3_" + label + "_join"),
        RemodelerAccess(pool=held).named("l07_runx3_" + label + "_access"),
        SilentHesContact(scaffold=two.hes.empty, partner=held,
                         assembled=silent).named("l07_hes1_runx3_" + label),
    )
