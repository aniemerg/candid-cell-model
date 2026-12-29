"""P01116 RHEA:19669. Wild-type KRAS reference in PMC8560773
supports SOS-assisted exchange and GAP-dependent hydrolysis. Assume
the same membrane access as HRAS and keep one guanine nucleotide
per KRAS in a closed short pulse. Captured KRAS retains GTP and one
RASA1 until escape or hydrolysis. Compare NRAS availability to SHOC2
as this pulse competes for RASA1. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_hras import HrasEncounter, RasRenewal, gef, active, gtp, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KrasExchange(RasRenewal):
    source = __doc__ + " Borrow NRAS unit exchange per T and intrinsic 0.05/T hydrolysis."


class KrasCapture(HrasEncounter):
    source = __doc__ + " Borrow HRAS 1/(U T) binding, 0.5/T escape and 1/T reset."


on = cell.stock(cytosol, "membrane_kras_gtp", U)
off = cell.stock(cytosol, "membrane_kras_gdp", U)
bound = cell.stock(cytosol, "rasa1_kras_gtp", U)
parts: tuple[Component, ...] = (
    KrasExchange(enzyme=gef, off=off, on=on, donor=gtp, displaced=gdp, pi=phosphate_c),
    KrasCapture(gap=active, on=on, off=off, complex_=bound, pi=phosphate_c),
    Access(pool=on).named("kras_gtp_access"),
)
start: dict[Stock, Quantity] = {on: 0 * U, off: 0 * U, bound: 0 * U}
