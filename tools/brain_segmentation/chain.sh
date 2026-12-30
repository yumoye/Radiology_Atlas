cd /home/user/w/FastSurfer; export PYTHONPATH=$PWD; S=/home/user/w/fast; M=$S/s/mri
while pgrep -f aparc_aseg_segfile >/dev/null; do sleep 3; done
python3 CerebNet/run_prediction.py --t1 $M/orig.mgz --asegdkt_segfile $M/aparc.mgz --conformed_name $M/orig.mgz --cereb_segfile $M/cereb.mgz --batch_size 2 --device cpu --viewagg_device cpu --threads 4 --sd $S --sid s > /home/user/w/cereb.log 2>&1
python3 HypVINN/run_prediction.py --sd $S --sid s --reg_mode none --threads 4 --batch_size 2 --device cpu --viewagg_device cpu --t1 /home/user/w/fast_t1.nii.gz --t2 /home/user/w/fast_t2.nii.gz > /home/user/w/hyp.log 2>&1
