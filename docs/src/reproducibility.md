# Reproducibility

Reproducibility is an important aspect of Longwing. In order to ensure the analysis is reproducible, a lot of metadata about the *Longwing Compiler* used to generate a *Longwing File* is stored within it.

If, when you generate views, the outputs are different than expected, it is likely due to a difference in *Longwing Compiler* versions. The version of the *Longwing Compiler* used to generate the *Longwing File* is stored in the metadata section of the file. You can see the version of the *Longwing Compiler* you are using by running `lw --version`. If these versions don't match, then try using the version described in the *Longwing File* metadata. 

The *Longwing Compiler* uses semantic versioning, so versions are described as X.Y.Z, where changes in only Z correspond to minor bug fix changes, changes in Y can include new features, but should not break any previous transformations and views (changes should also only correspond to bug fixes), and changes to X may break transformations. For X=0, changes in Y may include breaking changes and changes in Z may include new features.

If the same *Longwing Compiler* versions are generating different views, the next thing to look at is the rest of the metadata. Compare the *Project.toml* metadata generated with your *Longwing Compiler* version and the metadata in the *Longwing File*, these are the dependencies of the *Longwing Compiler*. Any changes should only be bug fixes or new features (no breaking changes).

Finally, you can compare the *Manifest.toml* metadata (the dependencies of the dependencies of the *Longwing Compiler*) and the *versioninfo* metadata which contains machine-specific information (e.g. operating system).
