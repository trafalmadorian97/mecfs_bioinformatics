# deCODE AWS Bucket

{{api_link("Certain tasks",module_path="mecfs_bio.build_system.task.decode_database")}} pertaining to the deCODE SomaScan proteomics study[@eldjarn2023large] require a few additional setup steps. These are as follows.


1.  Go to the deCODE summary data download page [here](https://www.decode.com/summarydata/).  Find _Large-scale plasma proteomics comparisons through genetics and disease associations_.  Click the link and agree to the terms and conditions.  You will be emailed an access key id and a secret access key.
2. Edit the file ` ~/.aws/credentials` by hand to add the block


```
[decode-download]
aws_access_key_id = ...
aws_secret_access_key = ...
```


filling in the credentials you received by email.