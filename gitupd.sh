#!/bin/bash

bname=$1

if [ "x$bname" != "x" ]; then
    git checkout master; git fetch upstream; git merge upstream/master; git push; git branch -D $bname; git push origin --delete $bname
fi

