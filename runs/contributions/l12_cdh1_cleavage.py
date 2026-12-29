"""Epithelial CDH1 cleavage competes with ankyrin retention.

Reactome R-HSA-2534206, Maretzky et al. 2005 (ADAM10 shedding) and
Marambaud et al. 2002 (PS1-dependent soluble 33 kDa CTF2 and cytosolic
catenin release). Restrict to unanchored surface CDH1:CTNNB1 pairs.
Count beta-catenin with the 38 kDa CTF1 through membrane cleavage.
Assume subsequent rapid dissociation into the same nuclear-eligible
cohort as l06_ank3, without inferring transcriptional activation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l06_ank3 import beta, pair
from runs.contributions.l09_aph1a import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinCleavage(Component):
    source = (
        "Borrow unsaturated unit-enzyme 1/T hazards for ADAM10 and "
        "PS1-containing secretase from the Notch module. Assume common "
        "membrane access and a 2.5/T ceiling allowing shedding, ANK3 "
        "retention and dissociation at unit partner amounts. Buffer water."
    )
    intact: Stock = reads_amount(U)
    sheddase: Stock = reads_amount(U)
    secretase: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    catenin: Stock = reads_amount(U)
    ceiling = parameter(2.5 / T, nonnegative=True)
    access = share(intact, capacity=ceiling * intact, grant=proportional)
    shedding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=shedding * sheddase * intact,
                 per_cycle=[spend(1, intact), form(1, shed), form(1, stub)])
    release = cycle(rate=cleavage * secretase * stub,
                    per_cycle=[spend(1, stub), form(1, residual), form(1, soluble), form(1, catenin)],
                    publish_extent=True)


shed = cell.stock(cytosol, "external_cdh1_ectodomain", U)
stub = cell.stock(cytosol, "surface_cdh1_ctf1_ctnnb1", U)
residual = cell.stock(cytosol, "cdh1_membrane_remnant", U)
soluble = cell.stock(cytosol, "soluble_cdh1_ctf2", U)
route = CadherinCleavage(intact=pair, sheddase=adam10, secretase=enzyme, shed=shed,
                         stub=stub, residual=residual, soluble=soluble, catenin=beta)
parts: tuple[Component, ...] = (route,)
# Compare nuclear CTNNB1 entry with varying ANK3. Shed = stub + soluble.
start: dict[Stock, Quantity] = {s: 0 * U for s in (shed, stub, residual, soluble)}
