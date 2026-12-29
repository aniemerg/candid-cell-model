"""FASN supplies free palmitate to the existing ACSL1 activation step.

R03 P49327 GO:0004312 with n=7. Human FAS reconstitution
(PMC24928, 16.5 nmol NADPH oxidized in a 30 min assay at 25 C)
supports coupled reducing demand. Use stoichiometry alone. Restrict
the output to C16:0, assume processive completion and return of
the internal carrier. Water and protons buffered. Cytosolic malonyl
input is preformed, distinct from the matrix donor used by MCAT.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l09_turnover import Access
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PalmitateSynthesis(Component):
    source = (
        "Effective completed-chain rate linear in each input at low load. "
        "Set unit-stock reductant demand to 1 U/T across seven rounds."
    )
    active: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1 / (14 * U * U * U * T), nonnegative=True)
    chain = cycle(
        rate=activity * active * primer * extender * reductant,
        per_cycle=[spend(1, primer), spend(7, extender), spend(14, reductant),
                   form(14, oxidized), form(8, free), form(1, acid), form(7, gas)],
        publish_extent=True,
    )


apo = cell.stock(cytosol, "apo_fasn_dimer", U)
active = cell.stock(cytosol, "active_fasn_dimer", U)
malonyl = cell.stock(cytosol, "malonyl_coa", U)
route = PalmitateSynthesis(active=active, primer=donor, extender=malonyl, reductant=nadph,
                          oxidized=nadp, free=coa, acid=palmitate, gas=gas)
parts: tuple[Component, ...] = (
    route,
    # Palmitate synthesis here, the C10 branch of l10b_olah_decanoate,
    # the elongase of l10_elovl2 and the decarboxylase of l10_mlycd all
    # spend this pool, so it is split here, in its owner's file.
    Access(pool=malonyl).named("malonyl_coa_access"),
    synthesis(apo, 0.05 * U / T, source="Assume dimer supply before AASDHPPT maturation."),
    degradation(active, 0.05 / T, source="Illustrative lifetime of 20 T spanning donor pulse."),
)
# With 1 U NADPH compare ACSL1 and PIGW extent to zero malonyl input.
# Pulse can consume that much NADPH. Per chain 2 + 7*3 = 16 + 7 carbons.
start: dict[Stock, Quantity] = {apo: 0 * U, active: 1 * U, malonyl: 0.5 * U}
