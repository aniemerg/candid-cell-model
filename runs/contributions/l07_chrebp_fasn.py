"""Carbohydrate-responsive FASN expression shares the MED17 site budget.

R-HSA-9856546, PMIDs 15664996 and 17148476. Use two ChREBP-MLX
heterodimers per competent unit as in l04_mlx. Borrow hepatic
glucose responsiveness using the cytosolic G6P signal of l03_mlxip
as an effective recruitment gate, without direct binding or depletion.
Use the USF1-equipped FASN stock as one initiation allocation.
Model alternative productive states rather than inferring physical
overlap of ChoRE with the proximal MED17 recruitment site.

At fixed 0.001 U FASN promoter, competent MLX and limiting MED17
compare glucose signal cohorts. Follow FASN message, apo dimers,
AASDHPPT use and palmitate. One occupied site retains one USF1
allocation and two copies each of MLX and MLXIPL. The same unit
cannot serve GLUT5 during occupancy. Existing FASN supply, maturation
and turnover handle both transcript sources.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mlxipl as ch, l07_med17 as f, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_agl import g6p
from runs.nuclear_inventory import cell, nucleus


class FasnChore(ch.CarbohydrateResponse):
    source = "R-HSA-9856546. Borrow 1 U G6P midpoint, 1/(U T) maximal capture and 2 T residence."


class FasnChOutput(f.MNTTemplate):
    source = "Match basal MED17-bound FASN initiation weight without a separate remodeling increment."


bound = cell.stock(nucleus, "fasn_usf1_chrebp_mlx_tandem", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
parts: tuple[Component, ...] = (
    FasnChore(factor=ch.factor, site=f.site, bound=bound, sugar=g6p),
    RemodelerAccess(pool=f.site).named("fasn_usf1_site_access"),
    FasnChOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=f.message),
)
