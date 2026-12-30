"""P34949 GO:0004476 and GO:0009298. Feed GMDS and dolichol loading.

doi:10.1111/febs.17230 Fig 1 gives MPI, PMM2 and GMPPB order.
PMC2676341 human fibroblast measurements motivate competing routes
for Man6P and caution against treating input as steady-state accumulation.
Compare MPI availability after F6P versus Man6P input. MPI reversibility
allows the latter to supply glycolysis at the expense of GDP-mannose.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import expression_sources
from runs.bridge_supply import assemble_supply
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_fbp2 import f6p
from runs.contributions.l12_gmds import mannose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannoseEntry(Component):
    source = (
        "Assume zinc-loaded MPI, primed PMM2 and active GMPPB machinery. "
        "Use dilute first-order substrate dependence and illustrative "
        "unity equilibrium ratios for isomerization and phosphomutation. "
        "Match the GMDS 1/T reference at unit enzymes and GTP. Restrict "
        "activation to an early pulse with little PPi back reaction."
    )
    mpi: Stock = reads_amount(U)
    pmm: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    branch = share(six, capacity=ceiling * six, grant=proportional)
    partition = share(one, capacity=ceiling * one, grant=proportional)
    isomerize = parameter(1 / (U * T), nonnegative=True)
    shift = parameter(1 / (U * T), nonnegative=True)
    activate = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # GMPPB Q9Y5P6, human apparent Km 11.45 uM for mannose-1-phosphate, PMID 33986552.
    # Assume 1000 micromolar per U for mannose_1_phosphate. Retain the original low-substrate slope.
    apparent_gmppb_one = parameter(0.01145 * U, within=(1e-8, 100000))
    # GMPPB Q9Y5P6, human apparent Km 12.13 uM for GTP, PMID 33986552.
    # Assume 1000 micromolar per U for gtp. Retain the original low-substrate slope.
    apparent_gmppb_nucleotide = parameter(0.01213 * U, within=(1e-8, 100000))
    supply = flow(source=fructose, target=six, rate=isomerize * mpi * fructose)
    return_flux = flow(source=six, target=fructose, rate=isomerize * mpi * six)
    prime = flow(source=six, target=one, rate=shift * pmm * six)
    reverse = flow(source=one, target=six, rate=shift * pmm * one)
    charge = cycle(rate=(activate * activator * one * nucleotide)
                 * apparent_gmppb_one / (apparent_gmppb_one + one)
                 * apparent_gmppb_nucleotide / (apparent_gmppb_nucleotide + nucleotide),
                   per_cycle=[spend(1, one), spend(1, nucleotide), form(1, donor), form(1, diphosphate)],
                   publish_extent=True)


six = cell.stock(cytosol, "mannose_6_phosphate", U)
one = cell.stock(cytosol, "mannose_1_phosphate", U)
mpi = cell.stock(cytosol, "active_mpi", U)
pmm = cell.stock(cytosol, "active_pmm2", U)
activator = cell.stock(cytosol, "active_gmppb_complex", U)
route = MannoseEntry(mpi=mpi, pmm=pmm, activator=activator, fructose=f6p, six=six, one=one,
                     nucleotide=gtp, donor=mannose, diphosphate=ppi)
parts: tuple[Component, ...] = (route,) + tuple(
    part for enzyme in (mpi, pmm, activator) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume unit supply at GMDS replacement rate."),
        degradation(enzyme, 0.05 / T, source="Borrow 20 T active lifetime from GMDS."),
    )
)
# Net F6P diversion equals change in both mannose phosphates plus charge extent.
start: dict[Stock, Quantity] = {six: 0 * U, one: 0 * U, mpi: 1 * U, pmm: 1 * U, activator: 1 * U}


# MPI (UniProt P34949, RHEA:12356) supplies the cytosol pool read by MannoseEntry.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MPI", mpi, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# Human PMM2, UniProtKB 2026_04 O15305. Release one free cytosolic chain per translation
# completion.
# UniProtKB O15305, RHEA:11140, inferred by similarity.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
pmm2_assembly, expression_birth_pmm2 = assemble_supply(
    parts, "PMM2", pmm, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="PMM2 precursor loss is illustrative. UniProtKB O15305 supports the assembly.",
)
parts = expression_birth_pmm2.parts
start.update(expression_birth_pmm2.start)
