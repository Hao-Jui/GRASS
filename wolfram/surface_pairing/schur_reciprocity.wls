(* Wall 30 s. Run with repository Wolfram RSS watchdog, at most 4 GiB. *)
$HistoryLength = 0;
(* Reuse the nonsymmetric Schur check and reflected-load discriminator. *)
Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "im_mechanism", "paired_schur.wl"}]];
