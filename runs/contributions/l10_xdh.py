"""P47989 RHEA:16669, PMID 8670112. PMID 32789757 distinguishes
NAD-dependent XDH from its oxidase form. Partition cytosolic
cofactor-loaded sites. Hypoxanthine competes with xanthine from GDA
and can also regenerate inosine via PNP. Count each purine ring once
through urate and include URAT1 import separately. Two electron pairs
per hypoxanthine reaching urate and one per incoming xanthine. Compare
LDH and PRDX5 inputs at fixed total sites as oxidase fraction varies.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l09_ada2 import base
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gda import xanthine
from runs.contributions.l11_urat1 import urate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineOxidation(Component):
    source = (
        "Assume 1 U competition scales for both bases and 1 U NAD "
        "half-saturation. Use common 1/T turnover as in the dilute PNP "
        "reference at unit inputs. Buffer water and protons. MAR04520 "
        "RHEA:68013, PMID 19941951 supports peroxide production. "
        "Select only the two-electron O2 route, omitting superoxide. "
        "Borrow XDH scales for oxidase with 1 U O2 midpoint. Assume "
        "fixed partition over pulse. Hepatocyte 139000 total copies "
        "(PMID 35579278) do not resolve oxidase fraction or copies/U."
    )
    enzyme: Stock = reads_amount(U)
    hypo: Stock = reads_amount(U)
    xan: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    oxidase_fraction = parameter(0, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    _sites = turnover * enzyme / (1 * U + hypo + xan)
    _scale = _sites * (1 - oxidase_fraction) * oxidized / (1 * U + oxidized)
    _xo = _sites * oxidase_fraction * gas / (1 * U + gas)
    xo_first = cycle(rate=_xo * hypo,
                     per_cycle=[move(1, hypo, xan), move(1, gas, peroxide)], publish_extent=True)
    xo_second = cycle(rate=_xo * xan,
                      per_cycle=[move(1, xan, product), move(1, gas, peroxide)], publish_extent=True)
    first = cycle(rate=_scale * hypo,
                  per_cycle=[move(1, hypo, xan), move(1, oxidized, reduced)], publish_extent=True)
    second = cycle(rate=_scale * xan,
                   per_cycle=[move(1, xan, product), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(cytosol, "active_xdh", U)
reaction = PurineOxidation(enzyme=active, hypo=base, xan=xanthine, product=urate,
                          oxidized=nad, reduced=nadh, gas=oxygen, peroxide=cytosolic)
# XDH forms a 2-chain enzyme. Mature XDH counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
xdh_assembly = homomer(
    "XDH", cytosol, active, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P47989 (XDH), RHEA:16669, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=base).named("hypoxanthine_access"),
    Access(pool=xanthine).named("cytosolic_xanthine_access"),
    synthesis(xdh_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
parts = (*parts, *xdh_assembly.parts)
start.update(xdh_assembly.start)
