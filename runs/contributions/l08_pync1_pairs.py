"""Bind l08_pync1 after l03_dtdp has reused its dTTP stock."""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_dctd import dctp, dtdp, dttp
from runs.contributions.l03_dtdp import dtdp as matrix_dp
from runs.contributions.l03_slc25a36 import ctp, ctp_m
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l08_pync1 import ThymidineExchange, active, local, matrix_dc, matrix_utp
from runs.contributions.l09_turnover import Access


route = ThymidineExchange(carrier=active, tc=dttp, tm=local, cc=ctp, cm=ctp_m,
                          dc=dctp, dm=matrix_dc, uc=utp, um=matrix_utp,
                          pc=dtdp, pm=matrix_dp).named("pync1_pairs_thymidineexchange")
parts: tuple[Component, ...] = (route, Access(pool=matrix_dp).named("matrix_dtdp_access"))
start: dict[Stock, Quantity] = {}
