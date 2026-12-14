function [targetScale, nIter, scaleList] = gmb_MoNoCle_scales()
% Spatial scales (mm) used to train the Brain MoNoCle multiscale normative
% model. Five chains of a base scale doubled nIter times (27 scales in total).
% Keep this in sync with the trained models in the Shiny app.

targetScale = 10.^(-0.57 + (0:4)*log10(2)/5);
nIter       = [5 5 4 4 4];

scaleList = [];
for i = 1:numel(targetScale)
    scaleList = [scaleList, targetScale(i) .* 2.^(0:nIter(i))]; %#ok<AGROW>
end
scaleList = sort(scaleList);
end