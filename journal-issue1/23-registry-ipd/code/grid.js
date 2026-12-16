/* The posted time grid used by the true-data test and the simulation. GRID=common_min (default, main analysis): both arms get the
 * same times, up to 0.95 x the SHORTER arm's longest observed time. GRID=common_max: same times up to 0.95 x the longer one.
 * GRID=per_arm: each arm its own grid to 0.95 x its own longest time (the construction used in earlier drafts of the paper). */
const MODE = process.env.GRID || 'common_min';
const PICK = { common_min: (a, b) => Math.min(a, b), common_max: (a, b) => Math.max(a, b), per_arm: (a) => a };
if (!PICK[MODE]) throw new Error('unknown GRID ' + MODE);
const last = ipd => Math.max(...ipd.map(r => r.time));
module.exports = { MODE, suffix: MODE === 'common_min' ? '' : '_grid_' + MODE, horizon: (own, other) => 0.95 * PICK[MODE](last(own), last(other)) };
