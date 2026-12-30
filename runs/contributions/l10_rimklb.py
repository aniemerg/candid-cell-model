"""Q9ULI2 RHEA:40043. PMC2943312 Table 1, recombinant RIMKLB:
similar maxima for beta-citrylglutamate and NAAG with roughly threefold
lower Km for citrate than NAA. Borrow the ratio in an optional neuronal
cohort with access to the RIMKLA release pathway. Keep cytosolic
beta-citrylglutamate separate from external NAALAD2 substrate.
Citrate use competes with ACLY. Each new amide consumes one glutamate
and one ATP, returning one ADP and Pi. Buffer protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_slc25a1 import citrate_c
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_rimkla import inside
from runs.contributions.l12_aspa import naa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GlutamateLigation(Component):
    source = (
        "Assume mutually exclusive citrate and NAA binding, common "
        "0.75 mM/U scale and 1 U NAA midpoint. Borrow RIMKLA ATP "
        "and Glu scales and 1/T maximum."
    )
    enzyme: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    naa: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bcg: Stock = reads_amount(U)
    naag: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = enzyme * glu / (glu + 1 * U) * atp / (atp + 1 * U)
    _scale = turnover * _available / (1 * U + 3 * citrate + naa)
    citrate_use = cycle(
        rate=_scale * 3 * citrate,
        per_cycle=[move(1, citrate, bcg), spend(1, glu), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    naa_use = cycle(
        rate=_scale * naa,
        per_cycle=[move(1, naa, naag), spend(1, glu), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_rimklb", U)
bcg = cell.stock(cytosol, "beta_citrylglutamate", U)
# Newly supplied RIMKLB must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_rimklb
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as rimklb_location
from runs.nuclear_inventory import cell as rimklb_inventory
from runs.contributions.l09_turnover import Access as rimklb_access
rimklb_unloaded = rimklb_inventory.stock(rimklb_location, "rimklb_unloaded", U)
rimklb_retirement = 0.1 / T

# RIMKLB (UniProt Q9ULI2, RHEA:40043) supplies the cytosol pool read by GlutamateLigation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "RIMKLB", rimklb_unloaded, 0 * U / T,
    source='Optional neural RIMKLB cohort.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    GlutamateLigation(enzyme=active, citrate=citrate_c, naa=naa, glu=glutamate,
                      atp=atp_c, adp=adp_c, pi=phosphate_c, bcg=bcg, naag=inside),
    *expression_birth.parts,
    degradation(rimklb_unloaded, rimklb_retirement, source="Borrow RIMKLA mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bcg: 0 * U}
start.update(expression_birth.start)
start[rimklb_unloaded] = 0 * U
parts = (*parts,
    rimklb_access(pool=rimklb_unloaded).named("bl_rimklb_unloaded_access"),
    rimklb_access(pool=active).named("bl_rimklb_competent_access"),
)
