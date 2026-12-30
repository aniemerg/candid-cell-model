"""Resolve ILS disposal after DHX8-dependent junction release.

R-HSA-9772351 and human and nematode terminal spliceosome structures
(doi:10.1038/s41586-024-07741-1) support TFIP11-assisted DHX15
activation. Represent one TFIP11 site and buffer C19L1, SYF1
and SDE2. Assume one effective ATP for productive disassembly. Human
cell data in PMC11139901 support DBR1 on excised lariats. Model
exposure after disassembly without claiming obligatory order. Water
and cofactors buffered. Stop at hydrolysis of the branch linkage.

CPX-26480 and doi:10.1038/s41422-019-0143-x. CWF19L2 clamps
the lariat in ILS1. Reserve one unit before TFIP11-assisted
disassembly. Assume the same 1 T unit capture as TFIP11. Each
new intron retains the upstream CDC40 until disassembly together
with SYF2 and PRP19. Count first, docked and ILS2 in CWF19L2 totals.
Compare 0.1 and 1 U CWF19L2 for free CDC40 and DBR1 supply.

CPX-26481. Reserve one DHX15 on the TFIP11 cohort. Assume 0.5 T
capture at unit DHX15 and 0.5 T disassembly at unit ATP. Only
free DHX15 turns over. At fixed enzyme vary ATP and follow bound
helicase and PRP19 available for new priming.

Use l04_dhx8 intron opportunities only. Do not repeat release of U2,
U5 or U6, already recycled independently of the stage markers. At
fixed upstream input vary DHX15 from 0.1 to 1 U. Follow TFIP11
availability and DBR1 output. Input accumulates across free ILS,
docked, ILS2, accessible lariat and linear intron. Docked plus ILS2 plus free TFIP11
is constant.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import delivery_sources
from runs import expression_sources
from runs.contributions.l04_dhx8 import ils
from runs.contributions.l04_priming import cdc40, syf2, tetramer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class IntronRelease(Component):
    source = (
        "R-HSA-9772351. Assume 1/T at unit partners for clamp, TFIP11 binding and hydrolysis "
        "and rapid nucleotide exchange, matching the DHX8 timescale."
    )
    cdc40: Stock = reads_amount(U)
    cwf19: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    syf2: Stock = reads_amount(U)
    prp19: Stock = reads_amount(U)
    ils: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    lariat: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(2 / (U * T), nonnegative=True)
    remodeling = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    clamp = cycle(rate=capture * ils * cwf19,
                  per_cycle=[spend(1, cwf19), move(1, ils, first)], publish_extent=True)
    bind = cycle(rate=capture * first * factor,
                 per_cycle=[spend(1, factor), move(1, first, docked)])
    # P16383, PMID 24304693. Human nuclear extract data place
    # GCFC2 on the large excised intron complex and suggest efficient
    # turnover. Assume rapid reversible occupancy on TFIP11 particles,
    # no direct helicase contact. Interpolate from half speed without
    # GCFC2 to 1.5 times basal at saturation to preserve the original
    # rate at 1 U free. One effective site, Kd 1 U, all assumed.
    # Compare free PRP19 and DBR1 substrate with equal intron input.
    # Fast exchange is limited here to a small occupied cohort.
    gcfc2: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.01, 100))
    load = cycle(rate=loading * helicase * docked * (0.5 + gcfc2 / (midpoint + gcfc2)),
                 per_cycle=[spend(1, helicase), move(1, docked, second)], publish_extent=True)
    release = cycle(
        rate=remodeling * second * atp,
        per_cycle=[move(1, second, lariat), form(1, helicase), form(1, factor), form(1, cwf19), form(1, cdc40),
                   form(1, syf2), form(1, prp19), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    debranch = flow(source=lariat, target=linear,
                    rate=hydrolysis * hydrolase * lariat, publish_total=True)


gcfc2 = cell.stock(nucleus, "available_gcfc2", U)
cwf19 = cell.stock(nucleus, "available_cwf19l2", U)
first = cell.stock(nucleus, "cwf19l2_major_ils1", U)
tfip11 = cell.stock(nucleus, "available_tfip11", U)
dhx15 = cell.stock(nucleus, "active_dhx15", U)
dbr1 = cell.stock(nucleus, "active_dbr1", U)
docked = cell.stock(nucleus, "tfip11_ils", U)
second = cell.stock(nucleus, "tfip11_dhx15_ils2", U)
lariat = cell.stock(nucleus, "released_major_lariat", U)
linear = cell.stock(nucleus, "linear_major_intron", U)
route = IntronRelease(gcfc2=gcfc2, cdc40=cdc40, cwf19=cwf19, first=first, second=second,
                      syf2=syf2, prp19=tetramer, ils=ils, factor=tfip11, docked=docked, helicase=dhx15, lariat=lariat,
                      hydrolase=dbr1, linear=linear, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=dhx15).named("dhx15_ils_access"),
    *(rule for enzyme in (dhx15, dbr1, gcfc2) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Effective nuclear delivery of active sites."),
        degradation(enzyme, 0.1 / T, source="Borrow DHX8 mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {
    gcfc2: 1 * U, cwf19: 1 * U, first: 0 * U, second: 0 * U,
    tfip11: 1 * U, dhx15: 1 * U, dbr1: 1 * U, docked: 0 * U, lariat: 0 * U, linear: 0 * U,
}


# DHX15 (UniProt O43143, RHEA:13065) supplies the nucleus pool read by IntronRelease.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DHX15", dhx15, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# DBR1 (UniProt Q9UK59) supplies the nucleus pool read by IntronRelease.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_dbr1 = expression_sources.replace_supply(
    parts, "DBR1", dbr1, route="nuclear", existing_message=True,
)
parts = expression_birth_dbr1.parts
start.update(expression_birth_dbr1.start)


# Human GCFC2 (UniProtKB P16383, GO:0005634 nucleus, IDA, PMID 24304693) supplies
# IntronRelease.
# Nuclear GCFC2 associates with the excised intron complex. Consider available GCFC2 during
# post-splicing complex turnover. A helicase contact or a catalytic role cannot be inferred
# from membership. PMID 24304693.
# Supply one available GCFC2. The response of intron turnover to that concentration is an
# approximation. Combine entry and attainment of competence in one delivery route.
# Human Protein Atlas hepatocytes, ENSG00000005436, 57 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 781/400 T from the UniProt chain length. Select GCFC2 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth_gcfc2 = delivery_sources.replace_supply(
    parts, "GCFC2", gcfc2, location="nucleus", route="entry",
    resident=True, residues=781, ncpm=57.0, precursor=False,
)
parts = expression_birth_gcfc2.parts
start.update(expression_birth_gcfc2.start)
