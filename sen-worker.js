'use strict';
importScripts('sen-survival.js'+location.search);
self.onmessage=({data})=>{
  try{
    const {matrix,time,event,names,clinical}=data;
    self.postMessage({model:senSurvival(matrix,time,event,names,clinical)});
  }catch(error){
    self.postMessage({error:error.message});
  }
};
