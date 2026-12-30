"""Align T2 to T1 (rigid, mutual information) and write both as input for the segmentation models."""
import os
W=os.path.join(os.environ.get("CERVICAL_WORK","work"),"")
os.chdir(W);os.makedirs("in",exist_ok=True)
import SimpleITK as sitk,numpy as np
S='';s='sub-brnoCeitec03'
t2=sitk.DICOMOrient(sitk.ReadImage(S+f't2/{s}.nii.gz',sitk.sitkFloat32),'LPS')
t1=sitk.DICOMOrient(sitk.ReadImage(S+f't1/{s}.nii.gz',sitk.sitkFloat32),'LPS')
print(t2.GetSize(),t2.GetOrigin(),t2.GetDirection(),t1.GetSize(),t1.GetOrigin(),t1.GetDirection())
R=sitk.ImageRegistrationMethod();R.SetMetricAsMattesMutualInformation(48);R.SetMetricSamplingStrategy(R.RANDOM);R.SetMetricSamplingPercentage(.15,1)
m=sitk.BinaryThreshold(t2,60,1e9,1,0);R.SetMetricFixedMask(m)
R.SetInterpolator(sitk.sitkLinear);R.SetOptimizerAsRegularStepGradientDescent(.5,1e-3,80);R.SetOptimizerScalesFromPhysicalShift()
R.SetInitialTransform(sitk.CenteredTransformInitializer(t2,t2,sitk.Euler3DTransform(),sitk.CenteredTransformInitializerFilter.GEOMETRY),False)
R.SetShrinkFactorsPerLevel([3,1]);R.SetSmoothingSigmasPerLevel([1,0])
T=R.Execute(t2,t1);print(T.GetParameters(),R.GetMetricValue())
sitk.WriteTransform(T,'t2_to_t1.tfm')
sitk.WriteImage(sitk.Cast(t2,sitk.sitkInt16),'in/t2.nii.gz')
sitk.WriteImage(sitk.Cast(t1,sitk.sitkInt16),'in/t1.nii.gz')
