"""A carbohydrate-responsive ACACA cohort competes for biotin loading.

R-HSA-9856550 and PMIDs 15664996, 16885160 and 17148476 support
hepatic ChREBP regulation. Borrow the FASN G6P response and two
MLXIPL:MLX heterodimers per element. Each effective translation
delivers an unbiotinylated ACC1 site. Existing HLCS loading remains
necessary to compete for bicarbonate, ATP and acetyl-CoA. Assume
rapid RNA export and implicit translation through the sole apo source.

Compare a 0.001 U responsive ACACA cohort at equal tandem supply
with limiting and sufficient biotin. Follow PKLR and FASN occupancy,
ACC2 maturation and malonyl-CoA delivery to FASN. Count one promoter
and two heterodimers in bound. Each loaded ACC1 carries one biotin
and charged enzyme additionally carries one bicarbonate carbon.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_acaca as acc, transcription as tx, translation as tr
from runs.contributions.l04_mlxipl import factor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chrebp_fasn import FasnChore, g6p
from runs.contributions.l07_znf410 import MotorDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AccOutput(MNTTemplate):
    source = "R-HSA-9856550. Match FASN promoter weight per occupied element."


class AccDelivery(MotorDelivery):
    source = "Borrow PKLR midpoint 0.001 U RNA and 0.05 U/T increment balancing 1 U apo-ACC1 loss."


site = cell.stock(nucleus, "acaca_chore", U)
bound = cell.stock(nucleus, "acaca_chrebp_mlx_tandem", U)
message, inactive = (cell.stock(cytosol, k, U) for k in ("acaca_message", "acaca_inactive"))
supply, = (r for r in acc.parts if isinstance(r, pt.Synthesis) and r.protein is acc.apo)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, message, inactive)}
parts: tuple[Component, ...] = (
    FasnChore(factor=factor, site=site, bound=bound, sugar=g6p).named("acaca_chore_contact"),
    AccOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("acaca_decay"),
    AccDelivery(message=message, supply=supply.produce),
)
