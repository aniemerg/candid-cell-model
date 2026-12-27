# Which changes are actually allowed?

*Third edition. [Second edition of this page](../second-edition/06-changes.md). The Python comes from [`examples/ch06_changes`](../../python-framework/examples/ch06_changes/).*

A glycogen chain attached to glycogenin contains twelve residues. Can a contributor infer that glycogen synthase has already extended it?

[The GYG1–GYS1 example](../parallel/rounds/R03/R03-C-188-CPX-26491/draft-02.md) supplies two histories. One starts from an eleven-residue primer and stipulates one extension. The other starts from a twelve-residue primer and stipulates none. Both chains now contain twelve. Only one history owes the extension donor a debit.

## Write the accounting, permission and behavior separately

```python
@dataclass(frozen=True)
class Chain:
    """Chain c, attached to its bearer at the recorded linkage."""

    name: str
    attached_to: str  # glycogenin g
    length: int  # residues
    growing_end: str  # identity of the growing end
    extensions: int = 0  # extension count since this primer was completed


@dataclass(frozen=True)
class Account:
    """One chain and the two pools its extension touches. Nothing else is tracked."""

    chain: Chain
    udp_glucose: int  # the donor pool
    udp: int  # the product pool
    suitable_end: bool
    competent_assembly: bool  # supplied. Donor presence alone does not establish it.


class NotPermitted(ValueError):
    """The change was asked of a state that does not meet its needs."""


def extend(before: Account) -> Account:
    """What follows if the chain is extended by one residue.

    Needs a suitable end, a competent assembly and an available donor. It sets
    no rate and does not say that the change happened.
    """
    if not before.suitable_end:
        raise NotPermitted("The growing end is not suitable.")
    if not before.competent_assembly:
        raise NotPermitted("The assembly is not competent.")
    if before.udp_glucose < 1:
        raise NotPermitted("No donor is available.")
    chain = before.chain
    return replace(
        before,
        chain=replace(chain, length=chain.length + 1, extensions=chain.extensions + 1),
        udp_glucose=before.udp_glucose - 1,  # one UDP-glucose leaves the donor pool
        udp=before.udp + 1,  # one UDP enters the product pool
    )


def current_length(account: Account) -> int:
    return account.chain.length


def donor_use_due_to_extension(account: Account) -> int:
    """Cumulative. One donor for each extension since the primer was completed."""
    return account.chain.extensions


def primer_length(account: Account) -> int:
    """With no other length changes, current length is primer length plus extensions."""
    return account.chain.length - account.chain.extensions
```

The description says what follows **if** this change happens. The reaction account is limited to the named quantities. It does not set a rate, establish competence from donor presence alone or reconstruct how many chains an assembly carries. A change in the association between the two proteins need not sever the attachment of the chain to its bearer.

With no other length changes, current length equals primer length plus the number of extensions. That balance admits either history above.

Supply the two histories.

```python
def primer(length: int) -> Account:
    chain = Chain("c", attached_to="g", length=length, growing_end="e")
    return Account(chain, udp_glucose=2, udp=0, suitable_end=True, competent_assembly=True)


eleven_then_one = extend(primer(11))  # an eleven-residue primer and one stipulated extension
twelve_then_none = primer(12)  # a twelve-residue primer and none
```

`current_length` is 12 for both. `donor_use_due_to_extension` is 1 for the first and 0 for the second. `primer_length` recovers 11 and 12. An author supplying only the completed count can support donor accounting. A reader asking when the donor became unavailable also needs completion times or a law.

## An endpoint difference can describe an unsupported route

In a [KMT2A reading](../parallel/rounds/R03/R03-D-048-Q03164/draft-01.md), two descriptions lead from an unmarked site to a site with one or three marks. The difference is two. Starting a new model at one mark does not license the transformation from one to three by subtraction. Keep the permitted starting forms on each change. Introduce an additional transition only with separate grounds.

Similarly, two descriptions of a single [DTD1 removal](../parallel/rounds/R03/synthesis-070/pairs.md#block-040) can agree about release of a carrier while leaving proton accounting unresolved. Give the carrier reader its supported answer. If a second component computes acidity from the missing balance, show where that calculation stops. An omitted species may be outside the scope of one report and decisive to another.

## Decide what constitutes one change

A broad description, a substrate-specific description and a measurement can refer to the same occurrence. Map the references before summing. In the [IMPA1 reading](../parallel/rounds/R03/R03-C-184-P29218/draft-01.md), several possible inputs give the same products. Counting the products can be easier than assigning the debit. Let the input identity remain an alternative constrained by the starting stock. Debiting every compatible substrate would invent extra occurrences.

A reversible exchange raises a different problem. Suppose one account reports five forward transfers and three reverse transfers, and another reports two forward transfers and no reverse transfers. Each has net movement two. Each could follow the same net balance. A reader counting use of the reverse route can distinguish them. Publish both nonnegative amounts when that question is part of the model.

## From a permitted change to a law

For a deliberately abstract extension exercise, provide a pool of two indivisible tokens. A chain gets an opportunity every T while eligible. Each successful extension spends one token. Give one eligible chain exclusive access beginning at zero. It extends at 1 and 2. If a second chain also qualifies at 1, both can act once. With one token and two ready chains, this timing rule leaves the allocation unresolved.

Changing a donor count is a run edit. Changing the delay is a parameter edit. Adding an alternative kind of terminus may require new state. Letting a second owner spend the same token independently would require a change in how the accounts are joined. These distinctions help an author locate the smallest sufficient addition.

## What Python forced here

- **A permitted change with no rate is a function.** `extend` takes an account and returns the next one. It says what follows if the change happens. Nothing calls it until an author stipulates the change or a law is added. [D21](../../python-framework/DECISIONS.md#decisions)
- **The needs are supplied facts.** `competent_assembly` is a field the caller fills in. No line computes it from the donor pool.
- **The linked effects are one expression.** `replace` builds the next account in one step. The length, the two pools and the count cannot be half applied.
- **The observe lines are functions.** Cumulative donor use is read from the chain's own history, so the two twelve-residue chains give different answers.
- **Not translated.** Permitted starting forms kept on each change, mapping several descriptions of one occurrence before summing, both directions of a reversible exchange, and the token exercise with its timing rule. None has a notation block. [G22](../../python-framework/DECISIONS.md#what-did-not-translate)

<!-- guide navigation -->

---

[← Assemblies and access](05-assemblies.md) · [Contents](README.md) · [Functions and regulation →](07-functions.md)
