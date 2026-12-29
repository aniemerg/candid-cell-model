"""Optional cytosolic Pol II cohort preceding shared RPAP3 assembly.

UniProt Q9UHW5 cautions that GPN3 activity is assigned by similarity
and PMID 21768307 found no isolated GPN3 hydrolysis in vitro. Use the
GPN1:GPN3 heterodimer (Q9HCN4, PMIDs 21768307 and 25241168) and assign
GTP turnover to GPN1. Human association and nuclear accumulation data
support a productive role but leave ordering relative to RPAP3 open.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l02_rpap3 import pol_sets
from runs.contributions.l08_gpn1 import pair as dimer
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GpnPreparation(Component):
    source = (
        "Hypothesize one effective GPN1 turnover per competent client "
        "set, pooling binding and release. Assume rapid nucleotide exchange "
        "and buffered water and protons. Choose 1 T per step at unit inputs "
        "to match RPAP3. Hold substrate stoichiometry equal to pol_sets."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    prepared: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * one * three,
                     per_cycle=[spend(1, one), spend(1, three), form(1, dimer)])
    prepare = cycle(rate=maturation * dimer * waiting * gtp,
                    per_cycle=[move(1, waiting, prepared), move(1, gtp, gdp), form(1, pi)],
                    publish_extent=True)


one = cell.stock(cytosol, "free_gpn1", U)
three = cell.stock(cytosol, "free_gpn3", U)
waiting = cell.stock(cytosol, "pol_ii_prior_to_gpn", U)
route = GpnPreparation(one=one, three=three, dimer=dimer, waiting=waiting,
                       prepared=pol_sets, gtp=gtp, gdp=gdp, pi=phosphate_c)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0 * U / T, source="Finite precursor pulse, no continuing supply.")
      for s in (one, three)),
    *(degradation(s, 0.05 / T, source="Assume 20 T lifetime before pairing.")
      for s in (one, three)),
    SharedDraw(pool=three).named("cytosol_free_gpn3_shared_draw"),
)
# At equal waiting sets and PAQosome vary GPN3 and follow nuclear Pol II.
# Each preparation moves one client and releases one GDP and phosphate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (one, three, waiting)}
