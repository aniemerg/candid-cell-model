"""Competition after ATP production by PGK, before ATP production by PKLR.

R03 O43175 GO:0004617 IMP 40378. Follow 3-PG into either phosphoserine
or 2-PG and phosphoenolpyruvate. Account for the pre-existing PEP pulse
when comparing pyruvate kinase extent. Match cytosolic glutamate across
conditions. All enzyme amounts and time scales are illustrative.

Recombinant human PHGDH (PMCID PMC8073719 Table 1) showed about 20-fold
higher reverse catalytic efficiency on phosphohydroxypyruvate (PHP) than
forward on 3-PG. Borrow this bias for unsaturated equal-cofactor conditions,
not an equilibrium constant. PSAT1 can draw PHP onward. Buffer H+, water
and enzyme cofactors. Approximate net downstream flow during the pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_gapdh import pg3
from runs.contributions.l10_pyruvate import pep
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineEntry(Component):
    source = (
        "PHGDH as above. Human PSAT1 Q9Y617 aminotransferase supplies "
        "the reversible MAR03841 link. Human PSAT DOI 10.1002/pro.4609 "
        "gives equilibrium about 10 toward phosphoserine. Assume equal "
        "activity scales. More cytosolic AKG can divert PSPH substrate "
        "back to PHP while retaining one amino group. Products are "
        "phosphoserine and 2-oxoglutarate. Assume PLP loaded. Choose 1/T "
        "PHP capture at unit enzyme and glutamate, comparable to reverse "
        "flux at 0.25 U NADH. Share 3-PG and NADH up to 3 pools per T."
    )
    enzyme: Stock = reads_amount(U)
    transaminase: Stock = reads_amount(U)
    pg: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidation = parameter(0.2 / (U * U * T), nonnegative=True)
    bias = parameter(20, nonnegative=True)
    psat_equilibrium = parameter(10, within=(0.001, 1000))
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    php_ceiling = parameter(10 / T, nonnegative=True)
    substrate_access = share(pg, capacity=ceiling * pg, grant=proportional)
    reducing_access = share(reduced, capacity=ceiling * reduced, grant=proportional)
    intermediate_access = share(intermediate, capacity=php_ceiling * intermediate, grant=proportional)
    product_access = share(product, capacity=php_ceiling * product, grant=proportional)
    forward = cycle(
        rate=oxidation * enzyme * pg * oxidized,
        per_cycle=[spend(1, pg), spend(1, oxidized), form(1, intermediate), form(1, reduced)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=bias * oxidation * enzyme * intermediate * reduced,
        per_cycle=[spend(1, intermediate), spend(1, reduced), form(1, pg), form(1, oxidized)],
        publish_extent=True,
    )
    return_amino = cycle(
        rate=transfer * transaminase * acceptor * product / psat_equilibrium,
        per_cycle=[spend(1, acceptor), spend(1, product), form(1, intermediate), form(1, amino)],
        publish_extent=True,
    )
    aminate = cycle(
        rate=transfer * transaminase * intermediate * amino,
        per_cycle=[spend(1, intermediate), spend(1, amino), form(1, acceptor), form(1, product)],
        publish_extent=True,
    )


class GlycolyticExit(Component):
    source = (
        "Human PGAM1 P18669 and ENO1 P06733, UniProt catalytic activities. "
        "Assume dilute 1 T forward wait per step at unit enzyme. "
        "MAR04363. PMID 31958502 enolase standard transformed Gibbs "
        "energy -2.8 kJ/mol at pH 7 and 298 K gives PEP/2PG ~3.09 "
        "under ideal mixing. Buffer water. Match the PGAM2 5:1 "
        "3PG/2PG bias to avoid a thermodynamic cycle between isozymes."
    )
    mutase: Stock = reads_amount(U)
    enolase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    rearrange = parameter(1 / (U * T), nonnegative=True)
    dehydrate = parameter(1 / (U * T), nonnegative=True)
    pep_ratio = parameter(3.09, within=(0.001, 1000))
    pg_ratio = parameter(5, nonnegative=True)
    # PCK1 can now supply 3PG to PHGDH and reverse PGK.
    # Count one phosphate and one C3 skeleton per free intermediate.
    shift = flow(source=before, target=after, rate=rearrange * mutase * before, publish_total=True)
    unshift = flow(source=after, target=before, rate=pg_ratio * rearrange * mutase * after,
                   publish_total=True)
    hydrate = flow(source=product, target=after, rate=dehydrate * enolase * product / pep_ratio,
                   publish_total=True)
    finish = flow(source=after, target=product, rate=dehydrate * enolase * after, publish_total=True)


phgdh, psat1, pgam1, eno1 = (
    cell.stock(cytosol, "active_" + name, U) for name in ("phgdh", "psat1", "pgam1", "eno1")
)
pg2 = cell.stock(cytosol, "phosphoglycerate_2", U)
php = cell.stock(cytosol, "phosphohydroxypyruvate", U)
phosphoserine = cell.stock(cytosol, "phosphoserine", U)
branch = SerineEntry(
    enzyme=phgdh, transaminase=psat1, pg=pg3, intermediate=php, oxidized=nad, reduced=nadh,
    amino=glutamate, acceptor=keto, product=phosphoserine,
)
exit_path = GlycolyticExit(mutase=pgam1, enolase=eno1, before=pg3, after=pg2, product=pep)
enzymes = (phgdh, psat1, pgam1, eno1)
parts: tuple[Component, ...] = (
    branch, exit_path,
    *(part for enzyme in enzymes for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply as in l10_gapdh."),
        degradation(enzyme, 0.05 / T, source="Assume mean lifetime 20 T as in l10_gapdh."),
    )),
)
# No prior material in these newly tracked downstream cohorts.
start: dict[Stock, Quantity] = {
    **{enzyme: 1 * U for enzyme in enzymes}, pg2: 0 * U, php: 0 * U, phosphoserine: 0 * U,
}
