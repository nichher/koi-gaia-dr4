#!/bin/bash
# fetch_epoch.sh IDS.txt OUTDIR : Gaia DR4 epoch astrometry and RVS epoch velocities, resumable
while read S K; do for t in EPOCH_ASTROMETRY EPOCH_PARAMETERS_RVS_SINGLE; do
 f=$2/${t}_$S.csv; [ -s $f ] && continue
 for i in 1 2 3 4 5 6; do c=$(curl -sS -m 90 "https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+$S&RETRIEVAL_TYPE=$t&RELEASE=Gaia+DR4&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_STANDARD" -o $f.tmp -w '%{http_code}' 2>/dev/null)
  if [ "$c" = 200 ]; then mv $f.tmp $f; break; else rm -f $f.tmp; sleep 4; fi; done; [ -s $f ] || echo "FAIL $K $t $c"; done; done < $1
