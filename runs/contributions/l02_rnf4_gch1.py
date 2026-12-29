"""PMID 15496512 human GCH1 proximal promoter reporter and
coimmunoprecipitation. Recruit RNF4 to promoter-bound NF-Y.
No isolated NFYC interaction or ubiquitin transfer assumed.
Resolve only the RNF4-sensitive increment. Leave the optional
l10_pts effective delivery at zero. Count GCH1 active sites per
translated chain assuming rapid decamer assembly in a permissive
cohort, following l06_gchfr site accounting.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tshb_promoter import ReporterBinding, ReporterOutput, ac, tx, tr
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l09_rnf4 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pts import gch1
from runs.contributions.l05_cap import CapPartner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GchCoactivation(ReporterOutput):
    source = (
        "Assume one RNF4 per trimer and 0.001 U responsive promoter "
        "as in TSHB. Borrow cap partner residence and implicit export."
    )


site, primed, joint = nuclear = tuple(cell.stock(nucleus, "gch1_" + label, U) for label in (
    "ccaat", "ccaat_nfy", "ccaat_nfy_rnf4",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "gch1_" + label, U) for label in (
    "mrna", "inactive_message", "ribosomes",
))
parts: tuple[Component, ...] = (
    ReporterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("gch1_nfy"),
    Access(pool=primed).named("gch1_promoter_access"),
    CapPartner(cap=primed, partner=free, occupied=joint).named("gch1_rnf4"),
    GchCoactivation(productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, available=joint, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("gch1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=gch1).named("translate_gch1"),
)
# Compare formate output at fixed GTP under varying PML capture.
# Each joint promoter retains one RNF4 and one NF-Y trimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
