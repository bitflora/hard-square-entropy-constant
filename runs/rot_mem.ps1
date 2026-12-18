# Log working set and peak of the rotated run every 30 s (until it exits).
$log = "runs\rot_mem.log"
while ($true) {
  $p = Get-Process hsq_rot2 -ErrorAction SilentlyContinue
  if ($p) { "{0:u} ws {1:N2} GB peak {2:N2} GB" -f (Get-Date), ($p.WorkingSet64/1GB), ($p.PeakWorkingSet64/1GB) | Add-Content $log }
  Start-Sleep 30
}
