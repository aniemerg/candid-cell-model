"""Competing access to the SAM allocation already shared by KMT2A and CDKAL1.

Vary NNMT activity at fixed SIRT1 supply. Follow KMT2A methyl transfers
and cytosolic nicotinamide remaining for salvage. SIRT1-derived equivalents
move from nucleus to cytosol and then into methylated product. Each NNMT
turn produces one SAH and removes one methyl equivalent from this budget.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions import l07_kmt2a as donor, l07_sirt1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NicotinamideMethylation(Component):
    source = (
        "P40261 rows 259064 and 259081 (IDA). Human cell metabolomics "
        "doi:10.1038/nchembio.1204 supports persistent 1-methylnicotinamide "
        "during a limited methyl supply. Assume net transfer of released "
        "nicotinamide to cytosol over 1 T and rapid nucleocytosolic access "
        "to the shared SAM and SAH pools. At 4 U donor and 1 U enzyme "
        "assume methylation matches transfer at 1/T per substrate."
    )
    active: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    # Nuclear NAMPT and export compete for the released pool.
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(released, capacity=ceiling * released, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # NNMT P40261, human apparent Km 0.43 mM for nicotinamide, PMID 21823666.
    # Assume 100 micromolar per U for nicotinamide. Retain the original low-substrate slope.
    apparent_nnmt_nam = parameter(4.3 * U, within=(1e-8, 100000))
    transfer = flow(source=released, target=nam, rate=transit * released, publish_total=True)
    methylate = cycle(
        rate=(activity * active * nam * sam)
                 * apparent_nnmt_nam / (apparent_nnmt_nam + nam),
        per_cycle=[spend(1, nam), spend(1, sam), form(1, product), form(1, sah)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nnmt", U)
nicotinamide = cell.stock(cytosol, "nicotinamide", U)
methylated = cell.stock(cytosol, "1_methylnicotinamide", U)
reaction = NicotinamideMethylation(
    active=active, released=l07_sirt1.nicotinamide, nam=nicotinamide,
    product=methylated, sam=donor.sam, sah=donor.sah,
)
supply = synthesis(active, 0.05 * U / T, source="Assume effective replacement at 1 U NNMT.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic KMT2A turnover timescale.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Empty cohort before release. No reference to endogenous nicotinamide levels.
start: dict[Stock, Quantity] = {active: 1 * U, nicotinamide: 0 * U, methylated: 0 * U}


# NNMT (UniProt P40261, RHEA:23884) supplies the cytosol pool read by
# NicotinamideMethylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NNMT", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
