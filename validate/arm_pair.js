/*
 * Pick the two DIFFERENT arms of a 2-arm trial to compare. The earlier `find(experimental) || arms[1]` and
 * `find(comparator) || arms[0]` could return the same arm twice (e.g. both labelled experimental), giving HR = 1.
 * determinable is false unless the arms are one experimental and one comparator; the direction of the HR is then
 * arbitrary (arms[1] against arms[0] when the labels do not settle it).
 */
'use strict';

function armPair(arms) {
  const e = arms.filter(a => a.role === 'experimental'), c = arms.filter(a => a.role === 'comparator');
  const other = a => arms.find(x => x !== a);
  let exp = arms[1], ctl = arms[0];
  if (c.length === 1) { ctl = c[0]; exp = other(ctl); }
  else if (e.length === 1) { exp = e[0]; ctl = other(exp); }
  return { exp, ctl, determinable: e.length === 1 && c.length === 1 };
}

module.exports = { armPair };
