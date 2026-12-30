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
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l03_bpgm import reserve, bpg, phosphate_c
from runs.contributions.l09_turnover import Access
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


class GammaPairing(Component):
    source = (
        "R-HSA-70494. PMID 6626557 human brain alpha-alpha, alpha-gamma "
        "and gamma-gamma dimers. Optional neuronal pulse. Treat active "
        "ENO1 as rapidly exchanging alpha-alpha subunit equivalents. "
        "Assume a free gamma can capture one alpha via rapid reassortment, "
        "competing with surface ENO1 delivery. Borrow unit association "
        "and 2 T residence, half statistical rate for identical partners. "
        "Protect explicitly paired subunits until dissociation."
    )
    alpha: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    hybrid: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mix = cycle(rate=binding * alpha * gamma,
                per_cycle=[spend(1, alpha), spend(1, gamma), form(1, hybrid)])
    split = cycle(rate=off * hybrid,
                  per_cycle=[spend(1, hybrid), form(1, alpha), form(1, gamma)])
    pair = cycle(rate=0.5 * binding * gamma * gamma, per_cycle=[spend(2, gamma), form(1, homo)])
    release = cycle(rate=off * homo, per_cycle=[spend(1, homo), form(2, gamma)])


class GlycolyticExit(Component):
    source = (
        "Human PGAM1 P18669 and ENO1 P06733, UniProt catalytic activities. "
        "Assume dilute 1 T forward wait per step at unit enzyme. "
        "MAR04363. PMID 31958502 enolase standard transformed Gibbs "
        "energy -2.8 kJ/mol at pH 7 and 298 K gives PEP/2PG ~3.09 "
        "under ideal mixing. Buffer water. Match the PGAM2 5:1 "
        "3PG/2PG bias to avoid a thermodynamic cycle between isozymes. "
        "PMID 6626557 purified human isozymes similar specific activity "
        "and 2PG Km about 30 µM. At assumed 100 µM/U use 0.3 U for "
        "both binding scales. Match prior dilute slope for each of two "
        "Mg-loaded sites per dimer. Compare PGAM1 return from PCK1."
    )
    mutase: Stock = reads_amount(U)
    enolase: Stock = reads_amount(U)
    hybrid: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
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
    _sites = enolase + 2 * hybrid + 2 * homo
    _available = dehydrate * _sites / (1 + (after + product) / (0.3 * U))
    hydrate = flow(source=product, target=after, rate=_available * product / pep_ratio,
                   publish_total=True)
    finish = flow(source=after, target=product, rate=_available * after, publish_total=True)


class MutasePriming(Component):
    source = (
        "MAR04371 uses l03_bpgm. Human cell study doi:10.1038/nchembio.2453 "
        "supports predominant His11 priming by 2,3-BPG and alternative "
        "1,3-BPG priming. Choose C2 phosphate transfer from 2,3-BPG and "
        "C1 from 1,3-BPG, giving 3-PG in either case. Assume 10:1 rate "
        "preference at equal amount and 10 T mean phosphate lifetime. "
        "At fixed GAPDH compare PHGDH access after replacing preloaded "
        "PGAM1 with bare sites. One retained phosphate per primed site."
    )
    bare: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    shunt: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    alternate = parameter(0.1 / (U * T), nonnegative=True)
    decay = parameter(0.1 / T, nonnegative=True)
    prime = cycle(rate=loading * bare * shunt,
                  per_cycle=[move(1, bare, active), move(1, shunt, product)], publish_extent=True)
    bypass = cycle(rate=alternate * bare * direct,
                   per_cycle=[move(1, bare, active), move(1, direct, product)], publish_extent=True)
    reset = cycle(rate=decay * active, per_cycle=[move(1, active, bare), form(1, pi)])


unprimed = cell.stock(cytosol, "unprimed_pgam1", U)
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
eno2 = cell.stock(cytosol, "free_eno2", U)
hybrid = cell.stock(cytosol, "eno1_eno2_dimer", U)
homo = cell.stock(cytosol, "eno2_homodimer", U)
exit_path = GlycolyticExit(mutase=pgam1, enolase=eno1, before=pg3, after=pg2, product=pep,
                           hybrid=hybrid, homo=homo)
enzymes = (phgdh, psat1, pgam1, eno1)
parts: tuple[Component, ...] = (
    branch, exit_path,
    GammaPairing(alpha=eno1, gamma=eno2, hybrid=hybrid, homo=homo),
    Access(pool=eno2).named("free_eno2_access"),
    synthesis(eno2, 0 * U / T, source="Optional gamma-enolase cohort."),
    degradation(eno2, 0.05 / T, source="Match ENO1 free lifetime."),
    MutasePriming(bare=unprimed, active=pgam1, shunt=reserve, direct=bpg, product=pg3, pi=phosphate_c),
    Access(pool=pgam1).named("primed_pgam1_access"),
    Access(pool=unprimed).named("unprimed_pgam1_access"),
    Access(pool=reserve).named("bpg23_priming_access"),
    degradation(pgam1, 0.05 / T, source="Assume 20 T lifetime. Bound phosphate exits with protein."),
    *(part for enzyme in (phgdh, psat1, unprimed, eno1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply as in l10_gapdh."),
        degradation(enzyme, 0.05 / T, source="Assume mean lifetime 20 T as in l10_gapdh."),
    )),
)
# No prior material in these newly tracked downstream cohorts.
start: dict[Stock, Quantity] = {
    **{enzyme: 1 * U for enzyme in enzymes}, unprimed: 0 * U, pg2: 0 * U, php: 0 * U, phosphoserine: 0 * U,
    eno2: 0 * U, hybrid: 0 * U, homo: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_phgdh = measured_lifetime("PHGDH", phgdh)
parts = life_phgdh.renew(parts)
start.update(life_phgdh.start)


life_psat1 = measured_lifetime("PSAT1", psat1)
parts = life_psat1.renew(parts)
start.update(life_psat1.start)
