clear; clc; close all
% question1-2.m
I = [15 -4 0;
     -4 24 0;
      0 0 5];
  
  % compute the eigenvalues and eigenvectors
  [V,D] = eig(I);
  
  % display the results
  disp('Eigenvalues:');
  disp(diag(D));
  disp('Eigenvectors:');
  disp(V);