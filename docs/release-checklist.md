# Before depositing

- Confirm the author name, affiliation and version in `CITATION.cff` and `.zenodo.json`; add an ORCID only if verified.
- Select a license you are entitled to grant. A common option is MIT for software and CC BY 4.0 for generated data/figures. No license has been assigned on your behalf. Add the appropriate license text and metadata before public release; if using separate licenses, state their scope clearly and ensure the Zenodo metadata is consistent. Do not let a platform default silently determine your license.
- Review the files for any confidential material, and confirm you have permission to distribute them. The unpublished manuscript PDF, third-party reference paper and internal manuscript revision notes are deliberately excluded.
- Check `python verify_archive.py` and `python reproduce.py smoke`.
- Create a GitHub repository named `robin-minimum-time-control` and upload the *contents* of this ZIP to the repository root, including hidden files.
- Link your GitHub account to Zenodo and enable the repository before creating a GitHub release. Use tag `v1.0.0` for this initial V2 reproducibility deposit, not a journal publication version.
- Confirm that the GitHub release is archived and that its version DOI resolves. Update the manuscript's availability statement with the actual URLs. You may also upload the ZIP directly to Zenodo as an alternative, rather than archiving the same release twice.

Official instructions:
- https://help.zenodo.org/docs/vcs/enable-repository/
- https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/
- https://help.zenodo.org/docs/vcs/describe-software/zenodo-json/
- https://docs.github.com/en/repositories/archiving-a-github-repository/referencing-and-citing-content
