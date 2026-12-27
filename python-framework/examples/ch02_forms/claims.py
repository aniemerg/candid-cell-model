"""Two claims from the CDK5R1 record, each attached to the exact form the source names."""

from cellmodel import Evidence, claim, enables, occurs_in, product, support

Q = product("Q15078", exact="Q15078")  # the base accession, explicitly used as a form
F = product("Q15078", exact="Q15078-PRO_0000004795")  # a processed product

alpha_tubulin_binding = enables("alpha-tubulin binding")

tubulin_Q = claim(
    subject=Q,
    relation=alpha_tubulin_binding,
    applies=occurs_in("UBERON:0000955"),
    support=support("ISS", row=431189),
)

tubulin_F = claim(
    subject=F,
    relation=~alpha_tubulin_binding,  # an explicit negative
    support=support("ISS", row=431145),
)

cdk5r1 = Evidence(
    "cdk5r1",
    claims=(tubulin_Q, tubulin_F),
    source="Reading R03-C-196-Q15078, draft 2. Both rows are recorded annotations.",
)
