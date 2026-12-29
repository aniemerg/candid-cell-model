"""Human-GEM MAR00083 RHEA:14002 and RHEA:49789. Retain the
peroxisomal BAAT reactions in l06_baat. doi:10.1002/hep.23954
supports bile salt passage through hepatocyte peroxisomes for
taurine conjugation. Extend net outward delivery to both glycine
conjugates, including the returning CDCA cohort. Assume no reverse
transport on the secretion timescale. Carrier identity and any local
energy cost remain unresolved.

Vary peroxisomal glycine and compare BSEP-mediated taurocholate
secretion at matched bile acid supply. Sum each glycine conjugate
over peroxisomal, cytosolic, sinusoidal and canalicular forms.
BSEP charges each secretion once and BAAT already releases CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l06_baat as local, l08_oatp1b1 as liver


class GlycineConjugateExport(Component):
    source = "Borrow the taurocholate lumped 1/T delivery coefficient under dilute occupancy."
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    export = flow(source=inside, target=outside, rate=delivery * inside, publish_total=True)


parts: tuple[Component, ...] = (
    GlycineConjugateExport(inside=local.glycocholate, outside=liver.gca).named("peroxisomal_gca_exit"),
    GlycineConjugateExport(inside=local.gcdca, outside=liver.gcdca).named("peroxisomal_gcdca_exit"),
)
start: dict[Stock, Quantity] = {}
