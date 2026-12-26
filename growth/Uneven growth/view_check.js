const fs=require("fs"), vm=require("vm");
const source=fs.readFileSync("Uneven expansion.html","utf8").split("<script>")[1].split("</script>")[0];
let elems={};
const ctx={document:{getElementById(id){return elems[id]??=( {value:'Nine overlapping waves',checked:false})}}};
vm.runInNewContext(source,ctx);let count=0;
for(let value of vm.runInNewContext("Object.keys(D)",ctx))for(let checked of [true,false])for(let k=0;k<6;k++){
 elems.case.value=value;elems.zoom.checked=checked;
 vm.runInNewContext("t="+k+"; draw()",ctx);
 let p=elems.plots.innerHTML;
 if((p.match(/<svg/g)||[]).length!==3||/undefined|NaN|Infinity/.test(p+elems.stats.innerHTML))throw Error('invalid');
 count++;
}
console.log('valid plot markup in '+count+' views');
