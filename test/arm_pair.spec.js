'use strict';
const test = require('node:test');
const assert = require('node:assert');
const { armPair } = require('../validate/arm_pair.js');

const pair = (r0, r1) => { const p = armPair([{ id: 0, role: r0 }, { id: 1, role: r1 }]); return [p.exp.id, p.ctl.id, p.determinable]; };

test('both arms experimental: compares arm 2 with arm 1, never an arm with itself', () => {
  assert.deepStrictEqual(pair('experimental', 'experimental'), [1, 0, false]);
});

test('labelled pairs keep their orientation', () => {
  assert.deepStrictEqual(pair('experimental', 'comparator'), [0, 1, true]);
  assert.deepStrictEqual(pair('comparator', 'experimental'), [1, 0, true]);
});

test('no role combination returns the same arm twice', () => {
  const roles = ['experimental', 'comparator', 'other'];
  for (const a of roles) for (const b of roles) { const [e, c] = pair(a, b); assert.notStrictEqual(e, c, `${a}/${b}`); }
});
