/* Build from an already-installed, pinned official npm tree. No downloads/scripts. */
const fs = require('node:fs');
const path = require('node:path');
const crypto = require('node:crypto');
const root = path.resolve(process.argv[2] || '/tmp/autokys3d-vendor-20261126');
const modules = path.join(root,'node_modules');
const sha = data => crypto.createHash('sha256').update(data).digest('hex');
const packages = [['three','0.180.0'],['lucide','0.468.0'],['esbuild','0.25.10']];
const lock = JSON.parse(fs.readFileSync(path.join(root,'package-lock.json')));
const metadata = packages.map(([name,version]) => {
  const p=JSON.parse(fs.readFileSync(path.join(modules,name,'package.json')));
  if(p.version!==version)throw Error('Unexpected version: '+name);
  const key=Object.keys(lock.packages).find(k=>k==='node_modules/'+name || k.endsWith('/node_modules/'+name));
  const info=lock.packages[key];
  if(!info.resolved.startsWith('https://registry.npmjs.org/'))throw Error('Not official npm: '+name);
  const licensePath=path.join(modules,name,name==='esbuild'?'LICENSE.md':'LICENSE');
  const license=fs.readFileSync(licensePath);
  fs.copyFileSync(licensePath,path.join(__dirname,'LICENSE.'+name));
  return {name,version,license:p.license,repository:p.repository,tarball:info.resolved,
    integrity:info.integrity,licenseSha256:sha(license)};
});
const result=require(path.join(modules,'esbuild')).buildSync({
  entryPoints:[path.join(__dirname,'vendor-entry.js')],absWorkingDir:__dirname,
  outfile:path.join(__dirname,'vendor.bundle.js'),bundle:true,format:'iife',
  globalName:'AutoKyS3DVendor',minify:true,legalComments:'inline',metafile:true,
  nodePaths:[modules],target:['chrome100','firefox110','safari16'],
});
const inputs=Object.keys(result.metafile.inputs).map(file=>({
  file:file.includes('node_modules/')?file.split('node_modules/')[1]:path.basename(file),
  sha256:sha(fs.readFileSync(path.resolve(__dirname,file))),
}));
const bundle=fs.readFileSync(path.join(__dirname,'vendor.bundle.js'));
fs.writeFileSync(path.join(__dirname,'vendor-manifest.json'),JSON.stringify({
  packages:metadata,buildCommand:'node build_vendor.cjs <official-npm-install-prefix>',
  inputFiles:inputs,bundle:{file:'vendor.bundle.js',bytes:bundle.length,sha256:sha(bundle)},
},null,2)+'\n');
console.log(JSON.stringify({bytes:bundle.length,sha256:sha(bundle),packages:metadata.map(p=>p.name+'@'+p.version)}));
