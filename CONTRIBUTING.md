
# Contributing to PySTAMPAS

Thank you for considering contributing to pystampas! We welcome contributions from everyone and are grateful for any help you can provide. This guide will help you understand how to contribute to our project using the forking workflow.

## Table of Contents

1. [Configure your fork](#configure-your-fork)
2. [Work on a new feature](#work-on-a-new-feature)
3. [Submit a Merge Request](#submit-a-merge-request)
4. [Code Style](#code-style)
5. [Running Tests](#running-tests)

## Configure your fork

1. **Fork the repository**: Click the "Fork" button at the top right of the repository page to create a copy of this repository under your GitLab account.

2. **Clone your fork**: Clone your forked repository to your local machine.
   ```bash
   git clone https://git@git.ligo.org/albert.einstein/pystampas.git
   cd pystampas
   ```

3. **Add the original repository as a remote**: This allows you to keep your fork up to date with the original repository.
   ```bash
   git remote add upstream git@git.ligo.org:pystamp/pystampas.git
   ```

## Work on a new feature

1. **Stay up to date**: Before starting work, ensure your fork is up to date by fetching the upstream repository (`https://git.ligo.org/pystamp/pystampas)`.
   ```bash
   git fetch upstream
   git checkout master
   git merge upstream/master
   ```


4. **Create a new branch**: Create a new branch for the feature you want to implement, and set it to track the upstream/master branch (to be able to keep it up to date).
   ```bash
   git checkout -b your-feature-name upstream/master
   ```


2. **Make your changes**: Implement your changes in the new branch.

3. **Test your changes**: Ensure that your changes do not break existing functionality and pass all tests.

## Submit a Merge Request

0. **Keep your branch up to date**: It is possible that new commits have been made to the main branch (`upstream/master`) while you were working in your own branch. You can keep your branch up to date using the same workflow as before.

```bash
	git checkout my-new-feature
	git fetch upstream
	git rebase upstream/master
	git push -f origin my-new-feature
 ```


1. **Push to your fork**: Push your branch to your forked repository (use the `--set_upstream`flag only if it is the first time you make a push).
   ```bash
   git push --set-upstream origin your-feature-name
   ```

2. **Open a Merge Request**: Navigate to the original repository and click the "New Merge Request" button. Select your branch from the head fork and the main branch from the base fork. 

3. **Review Process**: Your pull request will be merged once it is reviewed and approved.

## Code Style

- Follow [PEP 8](https://www.python.org/dev/peps/pep-0008/) guidelines.
- Use meaningful variable and function names.
- Write clear and concise comments and docstrings.
- Format your code with [Black](https://github.com/psf/black).

## Running Tests

1. **Run tests**: Execute the test suite to verify your changes.
   ```bash
   cd pystampas
   pytest test/
   ```

3. **Write tests**: If you are adding new features, write corresponding unit tests (you can look at the existing tests in `pystampas/test/` to get ideas of possible unit tests).

