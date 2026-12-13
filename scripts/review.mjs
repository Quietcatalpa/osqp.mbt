// Run after building examples/browser for the JS release target.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';

const root = new URL('../', import.meta.url);
const read = path => readFileSync(new URL(path, root), 'utf8').replaceAll('\r\n', '\n');
const fixture = file => read('examples/quickstart/' + file);
const args = fixture('request.txt').trim().split(/\s+/);
const expected = fixture('expected_output.txt');
const data = fixture('problem.qps');

const js = read('_build/js/release/build/examples/browser/browser.js');
const {runDemo} = await import('data:text/javascript;base64,' + Buffer.from(js).toString('base64'));
const solve = (argv, text = data) => runDemo(argv.join('\n'), text).replace(/\n*$/, '\n');
assert.equal(solve(args), expected);
assert.equal(solve(args, data.replaceAll('\n', '\r\n')), expected);
assert.match(solve(args, 'invalid'), /^error:/);
console.log('PASS  JS entry point, CRLF input and malformed data');

function checkPortfolio(report, floor) {
  assert.match(report, /^status\s+solved$/m);
  const [b, s, r] = ['BONDS', 'STOCKS', 'REIT'].map(name =>
    Number(report.match(new RegExp(name + ' = (\\S+)'))[1]));
  const variance = 4*b*b + 9*s*s + 16*r*r + 2*b*s + 2*b*r + 4*s*r;
  const shown = Number(report.match(/^objective\s+(\S+)/m)[1]);
  assert.ok(Math.abs(b+s+r-1) < 1e-7 && Math.min(b,s,r) >= -1e-7);
  assert.ok(2*b+5*s+8*r >= floor-1e-7);
  assert.ok(Math.abs(variance-shown) < 1e-5);
  return variance;
}
const original = checkPortfolio(solve(args), 5.5);
const tighter = checkPortfolio(solve(args, data.replace('RETURN 5.5', 'RETURN 6.5')), 6.5);
assert.ok(tighter > original);
const infeasible = solve(args, data.replace('RETURN 5.5', 'RETURN 9'));
assert.match(infeasible, /primal infeasible/);
assert.doesNotMatch(infeasible, /(?:BONDS|STOCKS|REIT) =/);
console.log('PASS  feasibility, objective, tighter constraint and infeasibility');
