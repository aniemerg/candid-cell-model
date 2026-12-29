"""O14793. PMC307655 reports latent myostatin activation by
BMP1-family proteases. PMID 14517293 supports ActRIIB followed by
ALK4 or ALK5 and SMAD2/3 signaling. Restrict to ALK4 and SMAD2 in
a muscle-cell pulse. Count precleaved latent dimer plus two retained
prodomains as one input. Use distinct available receptor pairs,
excluding those already engaged by BMP9.

At fixed latent input compare SMAD4 recruitment across BMP1 amounts.
Count one ligand dimer in each complex, one type II pair from capture
and one type I pair from recruitment. Count two activation phosphates
and two per new SMAD2 product. Existing SMAD4 assembly applies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l08_acvrl1 import EndothelialAlk1
from runs.contributions.l10_tgfbr1 import smad2, dual
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandRelease(Component):
    source = (
        "Lump cleavage and dissociation at half the pro-LOX scale "
        "for two assumed cuts, retaining two prodomain fragment sets. "
        "Borrow unit receptor encounter rates. Stable binding over "
        "the pulse. Assume one receptor pair of each type as for BMP9."
    )
    protease: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    type_two: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    type_one: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    cleave = parameter(0.5 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=cleave * protease * latent,
                   per_cycle=[move(1, latent, ligand), form(2, fragments)])
    capture = cycle(rate=bind * ligand * type_two,
                    per_cycle=[move(1, ligand, captured), spend(1, type_two)])
    recruit = cycle(rate=bind * captured * type_one,
                    per_cycle=[move(1, captured, poised), spend(1, type_one)], publish_extent=True)


class AlkFourSignal(EndothelialAlk1):
    source = (
        "Transfer ALK1 1/T activation at unit ATP and 0.5/T writing per "
        "chain at unit substrate and ATP. Pool both SMAD2 modifications."
    )


latent, ligand, fragments, two, captured, one, poised, active = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "extracellular_latent_mstn", "extracellular_mstn_dimer", "mstn_prodomain_fragments",
        "surface_actriib_pairs", "mstn_actriib", "surface_alk4_pairs",
        "mstn_actriib_alk4", "mstn_actriib_alk4_p",
    )
)
parts: tuple[Component, ...] = (
    LigandRelease(protease=bmp1, latent=latent, ligand=ligand, fragments=fragments,
                  type_two=two, captured=captured, type_one=one, poised=poised),
    AlkFourSignal(poised=poised, active=active, substrate=smad2, product=dual,
                  donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
