# Narration

The film's voice-over. One YAML file per stretch of the film, each a list of
scenes in running order:

```yaml
- scene: Claim_p9_2021_ztf
  say: >-
    Three years of a telescope that was looking for something else entirely.
```

`scene` is the class name `make list` prints. `say` is what the narrator says
over that scene. Every scene in the running order has exactly one entry;
`say: ""` leaves a scene to the music. `soundtrack.py` reads these files,
speaks them, lays them under the score and writes `out/planet9_film_sound.mp4`.

## Length

The narrator talks at about 2.6 words a second and starts half a second into
the scene. A line has to end before its scene does, so a scene of `d` seconds
holds at most `2.5 * (d - 2)` words. `soundtrack.py --check` prints every line
over that budget, and the build fails on a spoken line that overruns its scene.
Aim for 60 to 90 percent of the budget: the picture needs room.

## Numbers

Python draws, Rust computes, and the narrator reads. A value the workspace
computed is never typed into a line. Write a placeholder instead and it is
filled from `data/anim.json` when the line is spoken:

```yaml
say: The survey rules out {papers.p9-2021-ztf.cumulative|.0%} of the predicted orbits.
```

The part before `|` is a dotted path into `anim.json`; the part after is a
Python format spec. Years, published values quoted in the ledger, and counts
fixed by the film's own structure (five acts) may be typed directly. Most lines
are better with no number at all: the screen already shows it.

## Voice

Dry, quick and fond of the subject. The narrator has read every paper, likes
most of them and is surprised by nothing. The line should teach one thing the
picture alone does not, and it may be funny on the way.

- Say something true. Every factual statement has to be supported by the scene
  it plays over or by that paper's ledger entry. A joke is not a licence to
  overstate a result.
- Add to the screen; do not read it out. The headline and the claim are already
  on the card.
- Jokes are at the expense of the situation (a planet nobody has seen, a sample
  of six, a referee's patience), never of a named person. No invented quotes,
  motives or feelings for real people.
- Where our reproduction disagrees with the paper, say so plainly. That is the
  most interesting line in the scene.
- Short sentences. It will be heard once, at speed, by someone watching a plot.
- Write for the ear: "sigma" not "σ", "A U" not "AU", "about" not "~". No
  brackets, no citations beyond "Batygin and Brown", no stage directions.

Running jokes, to be used sparingly and never twice in a row: nobody has seen
it; the sample is small; the planet is always in the last place anyone looks;
somebody's telescope was built for something else.

## Pronunciation

`lexicon.yaml` maps words the synthesiser gets wrong to a spelling it gets
right (`Batygin: Bah-tee-gin`). Write the real word in the line and add it to
the lexicon.
