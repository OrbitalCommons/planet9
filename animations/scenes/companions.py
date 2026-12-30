"""Auto-generated companion scenes that frame every paper, prereq scene and act.

For every ledger entry this defines ``Claim_<crate>`` (played before the paper's
scene: the date on the publication ribbon, the citation and the claim under
test) and ``Adds_<crate>`` (played after: what the paper added, on the gauge it
moves, with the reproduced number against the published one). For every prereq
learning in ``content.PREFACE_LEARNING`` it defines ``Learn_<scene>``. For every
act in the manifest it defines ``ActCard_<act>`` (played before the act: its
question and its papers on the ribbon) and ``ActRecap_<act>`` (played after:
how each reproduction landed and where the act leaves the argument).

``manifest.running_order`` interleaves these around their parents, so scene
files stay about the physics.
"""
from manim import Scene

from p9_manim import acts, cards, content, contribution, ledger, manifest


def _named(cls, name):
    cls.__name__ = name
    cls.__qualname__ = name
    return name, cls


def _make_claim(entry):
    class _C(Scene):
        def construct(self):
            contribution.present_claim(self, entry)

    return _named(_C, "Claim_" + entry["crate"].replace("-", "_"))


def _make_adds(entry):
    class _A(Scene):
        def construct(self):
            contribution.present_contribution(self, entry)

    return _named(_A, "Adds_" + entry["crate"].replace("-", "_"))


def _make_learn(key, text):
    class _L(Scene):
        def construct(self):
            cards.present_learning(self, text)

    return _named(_L, "Learn_" + key)


def _make_act_card(act):
    class _C(Scene):
        def construct(self):
            acts.present_act_card(self, act)

    return _named(_C, "ActCard_" + act["act"])


def _make_act_recap(act):
    class _R(Scene):
        def construct(self):
            acts.present_act_recap(self, act)

    return _named(_R, "ActRecap_" + act["act"])


for _entry in ledger.entries():
    for _make in (_make_claim, _make_adds):
        _n, _c = _make(_entry)
        globals()[_n] = _c

for _key, _text in content.PREFACE_LEARNING.items():
    _n, _c = _make_learn(_key, _text)
    globals()[_n] = _c

for _act in manifest.acts():
    for _make in (_make_act_card, _make_act_recap):
        _n, _c = _make(_act)
        globals()[_n] = _c
