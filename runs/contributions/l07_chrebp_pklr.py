"""ChREBP-dependent hepatic L-PK replacement shares PEP and ADP.

R-HSA-9856539, PMIDs 14742444, 15664996 and 17148476 support
MLX-dependent hepatic carbohydrate response and tandem occupancy.
Use two ChREBP-MLX units already paired by l04_mlx per promoter.
Borrow G6P gating from the FASN response, leaving the erythrocyte
promoter outside this pulse. Export is rapid. Each translated chain
adds one effective catalytic site after implicit oligomer assembly.
The existing supply accounts for maturation, with no second loss.

At equal MLX and G6P vary an optional 0.001 U PKLR promoter. Follow
FASN access, PKLR site delivery, ADP charging and PEP available to
NANS. Count two of each transcription factor per occupied site,
one pyruvate per phosphate transferred to ADP or dGDP. No change to
kinetics or tetramer activity through the transcription signal.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l10_pyruvate as p, transcription as tx, translation as tr
from runs.contributions.l04_mlxipl import factor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_chrebp_fasn import FasnChore, g6p
from runs.contributions.l07_znf410 import MotorDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LiverPkOutput(MNTTemplate):
    source = "R-HSA-9856539. Match FASN weight per occupied tandem element."


class LiverPkDelivery(MotorDelivery):
    source = "Borrow 0.001 U RNA midpoint with 0.05 U/T extra site supply matching basal at saturation."


site = cell.stock(nucleus, "pklr_liver_site", U)
bound = cell.stock(nucleus, "pklr_chrebp_mlx_tandem", U)
message, inactive = (cell.stock(cytosol, k, U) for k in ("pklr_liver_message", "pklr_liver_inactive"))
supply, = (r for r in p.parts if isinstance(r, pt.Synthesis) and r.protein is p.pklr_unloaded)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, message, inactive)}
parts: tuple[Component, ...] = (
    FasnChore(factor=factor, site=site, bound=bound, sugar=g6p).named("pklr_chore"),
    LiverPkOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("pklr_liver_decay"),
    LiverPkDelivery(message=message, supply=supply.produce),
)
