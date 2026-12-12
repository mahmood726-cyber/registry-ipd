#!/usr/bin/env node
/* Counts of arm-role pairs among the 2-arm Tier A trials of the validation-grade set. Writes ../results/role_counts.json */
const fs=require('fs'),path=require('path');const REPO=process.env.REGISTRY_IPD_DIR||'C:/Projects/registry-ipd';
const R=require(path.join(REPO,'src','engine.js'));const cen=JSON.parse(fs.readFileSync(path.join(REPO,'realipd','census_full_aact.json')));
const c={};let tot=0,notpair=0;for(const n of cen.validation_grade_ncts_broad){const r=R.reconstruct(JSON.parse(fs.readFileSync(path.join(REPO,'cohort',n+'.json'))));if(r.tier!=='A'||r.arms.length!==2)continue;tot++;const k=r.arms.map(a=>a.role).join('/');c[k]=(c[k]||0)+1;if(k!=='experimental/comparator'&&k!=='comparator/experimental')notpair++;}
fs.writeFileSync(path.join(__dirname,'..','results','role_counts.json'),JSON.stringify({two_arm_tierA:tot,not_exp_comp_pair:notpair,pairs:c},null,1));console.log(tot,notpair,c);
