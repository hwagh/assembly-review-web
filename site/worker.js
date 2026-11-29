importScripts('occt-import-js.js','engine.js');
onmessage=async e=>{
  try{
    const wasm=await (await fetch('occt-import-js.wasm')).arrayBuffer();
    const d=await Engine.run(e.data.buf,{fileName:e.data.name,deflection:e.data.defl,search:e.data.search,moduleOptions:{wasmBinary:wasm},
      progress:(msg,f)=>postMessage({type:'progress',msg,f})});
    postMessage({type:'done',data:d});
  }catch(err){postMessage({type:'error',msg:String(err&&err.message||err)});}
};
