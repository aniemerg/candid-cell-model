"""Compete for GPAT4-derived LPA and FADS1-derived arachidonoyl-CoA.

At fixed polyunsaturated donor compare LPCAT3 transfer and lipin 1
delivery of ER DAG. Include one resident oleoyl and one incoming
arachidonoyl chain per new phosphatidate in the mixed ER pool.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_gpat3 import OleoylLPAAcylation, lpa
from runs.contributions.l10_ctdnep1 import pa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PolyunsaturatedAcylation(OleoylLPAAcylation):
    source = (
        "Q9NRZ5 RHEA:19709. UniProt polyunsaturated donor preference "
        "by similarity, Tokyo thesis A32656 Fig 9B mouse AGPAT4 mixed "
        "donors including 20:4-CoA. Select the 20:4 branch with DHA "
        "absent and assume acceptance of 1-oleoyl LPA in place of "
        "assayed palmitoyl LPA. Borrow GPAT3 dilute 1/T unit turnover "
        "and assume immediate mixing with the general ER PA cohort."
    )


active = cell.stock(cytosol, "er_active_agpat4", U)
parts: tuple[Component, ...] = (
    PolyunsaturatedAcylation(active=active, donor=acyl, acceptor=lpa, product=pa, released=coa),
    synthesis(active, 0 * U / T, source="Optional ER AGPAT4 cohort."),
    degradation(active, 0.05 / T, source="Borrow GPAT3 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
