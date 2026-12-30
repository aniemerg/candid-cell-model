"""Reversible ZMYND8 association with the GATAD2A NuRD subpopulation.

R-HSA-9940948. S2211124716312761 supports a substoichiometric
GATAD2A interaction without obligatory genome-wide recruitment.
Represent the ZNF532:ZNF592:ZNF687 complement by matched units.
One ZMYND8 per such unit is provisional. Use only the existing
MBD3-CHD4-CDK2AP1 assembly. Its bridge counts one functional GATAD2A
unit, without resolving homodimer size. Hepatocyte total copies
and half-lives do not specify free bridge or adaptor availability.

Compare 0 and 0.1 U complement at equal ZMYND8 and assembled NuRD.
Assume temporary diversion from generic MBD3 docking while associated.
Follow MBD3 site occupancy, CHD4 closure and free CHD4 exchange.
Retain one core equivalent of K27 activity per complex. Both paired
and retained states reserve ZMYND8 and complement, only retained also
holds an intact motor complex. No promoter-specific repression inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.acetylation import Deacetylation
from runs.contributions.l07_chd4_nurd import assembled
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class ZmyndContact(NucleosomeContact):
    source = "R-HSA-9940948. Assume common nuclear 1/(U T) capture and 2 T residence."


factor = cell.stock(nucleus, "free_zmynd8", U)
z3 = cell.stock(nucleus, "znf532_znf592_znf687_units", U)
paired = cell.stock(nucleus, "zmynd8_z3", U)
retained = cell.stock(nucleus, "zmynd8_z3_chd4_gatad2a_nurd", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, z3, paired, retained)}
parts: tuple[Component, ...] = (
    ZmyndContact(reader=factor, free=z3, bound=paired).named("zmynd8_z3_pair"),
    ZmyndContact(reader=paired, free=assembled, bound=retained).named("zmynd8_z3_nurd"),
    Deacetylation(catalyst=retained, substrate=acetylated, recovered=unmarked).named("zmynd8_erase"),
    RemodelerAccess(pool=paired).named("zmynd8_pair_access"),
    *(p for s in (factor, z3) for p in (
        RemodelerAccess(pool=s).named("zmynd8_access_" + s.key.replace(".", "_")),
        pt.synthesis(s, 0 * U / T, source="Optional nuclear partner pulse."),
        pt.degradation(s, 0.05 / T, source="Borrow CDK2AP1 20 T free lifetime."),
    )),
)


# ZMYND8 (UniProt Q9ULU4) supplies the nucleus pool read by ZmyndContact.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ZMYND8", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
