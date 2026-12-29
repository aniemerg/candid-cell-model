"""SUFU protection competes with loss of mobile full-length GLI3.

PMID 20463034 found destabilization of full-length Gli3 in the
absence of Sufu in mouse cells. Test the fully protected limit during
the human pre-entry pulse. Lump loss across unobserved trafficking.
Do not transfer the nuclear SPOP enzyme to the cytosol. No inference
about the repressor or the stability of post-entry modified forms.

Compare GLI3-dependent GLI1 output as SUFU varies with the same
GLI3 and IFT supply. Add cumulative loss to all free, SUFU-bound,
ciliary and nuclear GLI3 states. GLI1 autoregulation and GLI3 share
one message, decay and translation route in l07_gli1_sufu.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli3_ift import mobile
from runs.protein_turnover import degradation, synthesis


parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_gli3_access"),
    synthesis(mobile, 0 * U / T, source="Optional full-length GLI3 pulse without replacement."),
    degradation(mobile, 0.1 / T, source="Assume 10 T accessible lifetime as for STK36."),
)
start: dict[Stock, Quantity] = {}
