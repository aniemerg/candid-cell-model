"""Q9ULM6. Human CCR4a complex reconstitution
doi:10.1038/s41467-019-11094-z and miRNA-associated destabilization
PMID 20065043. Resolve the alternative CAF1 partner on the existing
optional guide targets. Assume one mutually exclusive CCR4 site per
CAF1. Use equal kinetics on both targets and both CCR4 paralogs.
No paralog-specific preference or nuclear coactivation inferred.

At fixed scaffold and CNOT6L message compare absent and supplied CNOT6
for CCR4b assembly and guide return. One of each protein per occupied
module. One RNA moves to inactive, returning one guide and 68 AMP
per shortening. Only free CCR4a turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l04_cnot6l as other
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ccr4aShortening(other.module.GuidedShortening):
    source = "Borrow 1/(U T) effective 80 to 12 A shortening from CCR4b."


enzyme = cell.stock(cytosol, "free_cnot6", U)
complete = cell.stock(cytosol, "cnot1_cnot7_cnot6", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional CCR4a pulse."),
    degradation(enzyme, 0.1 / T, source="Match CCR4b 10 T free lifetime."),
    Access(pool=enzyme).named("free_ccr4a_access"),
    # Match 2/(U T) binding and 0.5/T release in CCR4b capture.
    CapPartner(cap=other.module.assembled, partner=enzyme, occupied=complete).named("ccr4a_capture"),
    *(Ccr4aShortening(enzyme=complete, occupied=bound, inactive=inactive,
                      ready=other.vapa.ready, amp=other.module.caf.amp).named("ccr4a_shorten_" + name)
      for name, bound, inactive in (
          ("vapa", other.vapa.bound, other.inactive),
          ("cnot6l", other.module.target.held, other.module.target.inactive),
      )),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, complete: 0 * U}


# CNOT6 (UniProt Q9ULM6, GO:0003713) supplies the cytosol pool read by CapPartner.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CNOT6", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
