"""Partition the shared Mediator core between two kinase modules and PICs.

Human CDK19-containing Mediator (PMID 22117896) and module exclusion
of Pol II (PMC9207880) motivate a structural branch. Assume the CDK19
paralog excludes docking like CDK8, without assigning a transcriptional
sign to phosphorylation of an unspecified serine (Q9BWU1). More module
can limit core for l04_mediator_pic even with catalytic rates unchanged.
Count one core in each occupied state, including this new complex.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_mediator import MediatorPartition, core
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Cdk19Partition(MediatorPartition):
    source = (
        "Borrow CDK8 association 1/(U T) and dissociation 0.5/T. "
        "Assume buffered cyclin C, MED12 and MED13 for new modules."
    )


module = cell.stock(nucleus, "cdk19_kinase_module", U)
bound = cell.stock(nucleus, "cdk19_module_mediator", U)
parts: tuple[Component, ...] = (
    Cdk19Partition(core=core, module=module, complexed=bound),
    RemodelerAccess(pool=module).named("cdk19_module_access"),
    synthesis(module, 0.005 * U / T, source="Illustrative minor cohort at one fifth of CDK8 input pool."),
    degradation(module, 0.05 / T, source="Assume free module lifetime 20 T and protection on core."),
)
start: dict[Stock, Quantity] = {module: 0.1 * U, bound: 0 * U}
