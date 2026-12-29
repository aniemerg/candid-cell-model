"""Resolve ILS disposal after DHX8-dependent junction release.

R-HSA-9772351 and human and nematode terminal spliceosome structures
(doi:10.1038/s41586-024-07741-1) support TFIP11-assisted DHX15
activation. Represent one TFIP11 site and buffer C19L1, SYF1
and SDE2. Assume one effective ATP for productive disassembly. Human
cell data in PMC11139901 support DBR1 on excised lariats. Model
exposure after disassembly without claiming obligatory order. Water
and cofactors buffered. Stop at hydrolysis of the branch linkage.

Use l04_dhx8 intron opportunities only. Do not repeat release of U2,
U5 or U6, already recycled independently of the stage markers. At
fixed upstream input vary DHX15 from 0.1 to 1 U. Follow TFIP11
availability and DBR1 output. Input accumulates across free ILS,
docked, accessible lariat and linear intron. Docked plus free TFIP11
is constant.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_dhx8 import ils
from runs.contributions.l04_priming import syf2, tetramer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class IntronRelease(Component):
    source = (
        "R-HSA-9772351. Assume 1/T at unit partners for each step "
        "and rapid nucleotide exchange, matching the DHX8 timescale."
    )
    syf2: Stock = reads_amount(U)
    prp19: Stock = reads_amount(U)
    ils: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    lariat: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    remodeling = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * ils * factor,
                 per_cycle=[spend(1, factor), move(1, ils, docked)])
    release = cycle(
        rate=remodeling * helicase * docked * atp,
        per_cycle=[move(1, docked, lariat), form(1, factor), form(1, syf2), form(1, prp19), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    debranch = flow(source=lariat, target=linear,
                    rate=hydrolysis * hydrolase * lariat, publish_total=True)


tfip11 = cell.stock(nucleus, "available_tfip11", U)
dhx15 = cell.stock(nucleus, "active_dhx15", U)
dbr1 = cell.stock(nucleus, "active_dbr1", U)
docked = cell.stock(nucleus, "tfip11_ils", U)
lariat = cell.stock(nucleus, "released_major_lariat", U)
linear = cell.stock(nucleus, "linear_major_intron", U)
route = IntronRelease(syf2=syf2, prp19=tetramer, ils=ils, factor=tfip11, docked=docked, helicase=dhx15, lariat=lariat,
                      hydrolase=dbr1, linear=linear, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    *(rule for enzyme in (dhx15, dbr1) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Effective nuclear delivery of active sites."),
        degradation(enzyme, 0.1 / T, source="Borrow DHX8 mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {
    tfip11: 1 * U, dhx15: 1 * U, dbr1: 1 * U, docked: 0 * U, lariat: 0 * U, linear: 0 * U,
}

