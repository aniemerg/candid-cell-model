"""Q9BW61. PMC1951502 and doi:10.1038/s41467-026-68375-7
support mammalian DDB1–DET1–DDA1 and COP1 recruitment. Track
an extra unassembled cohort in the nucleus. Exclude precommitted
COP1:DET1 sets supplied via l12_cdk10. One catalytic arm per
equivalent with COP1 conformational and oligomeric exchange
implicit. Compare shared c-Jun commitment and MEIS2 disposal.
Hepatocyte total 30700 copies (PMID 35579278) does not set the
nuclear DDA1 pulse or accessible DDB1 fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_cop1 import JunRecognition, client, tagged, nuclear_donor
from runs.contributions.l09_crbn import Assembly, ddb1, cul4a
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DddAssembly(Assembly):
    source = (
        "Assume one DET1 with available regulatory UBE2E, one DDA1 "
        "and one DDB1. Borrow CRL4A 1 T unit-input assembly also "
        "for subsequent COP1 and CUL4A–RBX1 recruitment. Count "
        "one DDD in each assembled and client-bound arm."
    )


dda1, det1, cop1, ddd, active, bound = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_dda1", "det1_ube2e", "available_cop1", "ddb1_det1_dda1_ube2e",
        "crl4a_ddd_cop1", "crl4a_ddd_cop1_jun",
    )
)
parts: tuple[Component, ...] = (
    DddAssembly(scaffold=ddb1, adaptor=dda1, receptor=det1, active=ddd).named("ddd_recruitment"),
    DddAssembly(scaffold=cul4a, adaptor=ddd, receptor=cop1, active=active).named("ddd_cop1"),
    JunRecognition(ligase=active, client=client, bound=bound,
                   package=nuclear_donor, tagged=tagged).named("ddd_jun_transfer"),
    Access(pool=active).named("ddd_cop1_access"),
    Access(pool=bound).named("ddd_jun_access"),
    synthesis(dda1, 0 * U / T, source="Optional additional DDA1 pulse with finite DET1 and COP1."),
    degradation(active, 0.1 / T, source="Borrow intact 10 T lifetime from l12_cdk10."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(dda1))
