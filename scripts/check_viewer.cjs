// Exercise the actual browser worker and compare its outputs with the published data.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const root = path.resolve(__dirname, '..');
const data = JSON.parse(fs.readFileSync(path.join(root, 'data/orbit.json'), 'utf8'));
const source = fs.readFileSync(path.join(root, 'web/solver.js'), 'utf8');
let result;
const worker = {postMessage(value) { result = value; }};
vm.runInNewContext(source, {self: worker});
for (const n of [1536, 6144, 12288]) {
  worker.onmessage({data: {data, n}});
  assert.ok(!result.error, result.error);
  assert.equal(result.steps, n);
  assert.ok(result.position < 1e-6 && result.velocity < 1e-6 && result.relativeClosure < 1e-6);
  assert.ok(result.maxDrift < 1e-7 && result.symplecticError < 1e-7);
  assert.equal(result.pair, 'CD');
  assert.ok(Math.abs(result.distance - 0.372863300644) < 2e-5);
  assert.equal(result.modes.length, 4);
  if (n === 12288) {
    const modes = data.dop853_runs.at(-1).nontrivial_multipliers_upper_half_plane;
    result.modes.forEach((mode, i) => {
      assert.ok(Math.hypot(mode.real-modes[i][0], mode.imag-modes[i][1]) < 1e-6);
    });
  }
  console.log(n, 'steps: return errors', result.position, result.velocity, 'and four elliptic pairs');
}
