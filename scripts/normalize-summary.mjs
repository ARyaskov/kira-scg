#!/usr/bin/env node
import fs from 'node:fs';
import path from 'node:path';

const [,, mode, inputPath, outputPath] = process.argv;

if (!mode || !inputPath || !outputPath) {
  console.error('Usage: normalize-summary.mjs <load|qc> <input.json> <output.json>');
  process.exit(2);
}

const raw = fs.readFileSync(inputPath, 'utf8');
const data = JSON.parse(raw);

const basenameAny = (p) => {
  const win = path.win32.basename(p);
  const posix = path.posix.basename(p);
  return win.length <= posix.length ? win : posix;
};

if (mode === 'load') {
  data.input_dir = '<INPUT_DIR>';
  if (data.files && typeof data.files === 'object') {
    for (const key of ['matrix', 'features', 'barcodes']) {
      if (typeof data.files[key] === 'string') {
        data.files[key] = basenameAny(data.files[key]);
      }
    }
  }
} else if (mode === 'qc') {
  data.input_dir = '<INPUT_DIR>';
  data.threads = "<THREADS>";
  if (data.normalization && typeof data.normalization === 'object') {
    data.normalization.simd = '<SIMD>';
  }
} else {
  console.error(`Unknown mode: ${mode}`);
  process.exit(2);
}

fs.writeFileSync(outputPath, `${JSON.stringify(data, null, 2)}\n`);
