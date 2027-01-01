// Run after: wasm-bindgen --target nodejs (see the README).
const assert = require("node:assert");
const { ThermoSession } = require(require("node:path").resolve(process.argv[2]));

const session = new ThermoSession();
const tm = session.calcTm("AGCGGATAACAATTTCACAC");
assert(tm > 40 && tm < 70, `${tm}`);
let state = 5n;
let template = "";
for (let i = 0; i < 600; i++) {
  state = (state * 6364136223846793005n + 1n) % 2n ** 64n;
  template += "ACGT"[Number(state >> 62n)];
}
const { pairs } = JSON.parse(session.design(template, 100, 300, 3));
assert(session.calcHairpin("GGGCGCTTTTGCGCCC") < -1);
assert(session.calcDimer("ACGTACGTACGT", "ACGTACGTACGT") < -5);
assert.strictEqual(pairs.length, 3);
assert.throws(() => session.calcTm("ACGZ"), /invalid base/);
console.log(`wasm ok, Tm ${tm.toFixed(2)}, ${pairs.length} pairs`);
