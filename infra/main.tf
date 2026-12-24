# AWS resources for running the pipeline on AWS Batch: one private bucket, one
# small network, three roles and one queue that starts a single machine on demand.
# `terraform destroy` removes all of it, including the files in the bucket.

terraform {
  required_version = ">= 1.10"
  required_providers {
    aws = {
      source  = "hashicorp/aws"
      version = "~> 6.0"
    }
  }
}

provider "aws" {
  region = var.region
  default_tags {
    tags = local.tags
  }
}

variable "region" {
  type    = string
  default = "us-east-2"
}

variable "instance_type" {
  description = "x86-64 machine type. The default can be used on the AWS free plan."
  type        = string
  default     = "m7i-flex.large"
}

variable "max_vcpus" {
  description = "Upper limit for the queue. The default allows one machine of the default type."
  type        = number
  default     = 2
}

locals {
  name = "germline-pipeline"
  tags = { Project = local.name }

  # Installed on each machine and mounted into the task containers by Nextflow
  aws_cli_version = "2.44.8"
  aws_cli_sha256  = "26bcf80dd4a42ea441b4d0e6a993bc517814e4aa2af56d9b943996148cbeae32"
}

# ---- Storage ----

resource "aws_s3_bucket" "data" {
  bucket_prefix = "${local.name}-"
  force_destroy = true
}

resource "aws_s3_bucket_public_access_block" "data" {
  bucket                  = aws_s3_bucket.data.id
  block_public_acls       = true
  block_public_policy     = true
  ignore_public_acls      = true
  restrict_public_buckets = true
}

data "aws_iam_policy_document" "tls_only" {
  statement {
    effect    = "Deny"
    actions   = ["s3:*"]
    resources = [aws_s3_bucket.data.arn, "${aws_s3_bucket.data.arn}/*"]
    principals {
      type        = "*"
      identifiers = ["*"]
    }
    condition {
      test     = "Bool"
      variable = "aws:SecureTransport"
      values   = ["false"]
    }
  }
}

resource "aws_s3_bucket_policy" "data" {
  bucket     = aws_s3_bucket.data.id
  policy     = data.aws_iam_policy_document.tls_only.json
  depends_on = [aws_s3_bucket_public_access_block.data]
}

# In case the bucket outlives the run
resource "aws_s3_bucket_lifecycle_configuration" "data" {
  bucket = aws_s3_bucket.data.id
  rule {
    id     = "expire"
    status = "Enabled"
    filter {}
    expiration {
      days = 7
    }
    abort_incomplete_multipart_upload {
      days_after_initiation = 1
    }
  }
}

resource "aws_cloudwatch_log_group" "tasks" {
  name              = "/${local.name}/tasks"
  retention_in_days = 7
}

# ---- Network ----

resource "aws_vpc" "main" {
  cidr_block           = "10.0.0.0/24"
  enable_dns_support   = true
  enable_dns_hostnames = true
  tags                 = { Name = local.name }
}

resource "aws_internet_gateway" "main" {
  vpc_id = aws_vpc.main.id
  tags   = { Name = local.name }
}

data "aws_ec2_instance_type_offerings" "zones" {
  location_type = "availability-zone"
  filter {
    name   = "instance-type"
    values = [var.instance_type]
  }
}

# A public subnet avoids a NAT gateway, which costs more than the machine
resource "aws_subnet" "public" {
  vpc_id                  = aws_vpc.main.id
  cidr_block              = "10.0.0.0/25"
  availability_zone       = sort(data.aws_ec2_instance_type_offerings.zones.locations)[0]
  map_public_ip_on_launch = true
  tags                    = { Name = local.name }
}

resource "aws_route_table" "public" {
  vpc_id = aws_vpc.main.id
  route {
    cidr_block = "0.0.0.0/0"
    gateway_id = aws_internet_gateway.main.id
  }
  tags = { Name = local.name }
}

resource "aws_route_table_association" "public" {
  subnet_id      = aws_subnet.public.id
  route_table_id = aws_route_table.public.id
}

resource "aws_vpc_endpoint" "s3" {
  vpc_id          = aws_vpc.main.id
  service_name    = "com.amazonaws.${var.region}.s3"
  route_table_ids = [aws_route_table.public.id]
  tags            = { Name = local.name }
}

# Nothing can connect to the machine. It can only open HTTPS connections.
resource "aws_security_group" "machine" {
  name        = "${local.name}-machine"
  description = "No inbound traffic, outbound HTTPS only"
  vpc_id      = aws_vpc.main.id
  egress {
    description = "Container images, AWS CLI, S3 and AWS APIs"
    from_port   = 443
    to_port     = 443
    protocol    = "tcp"
    cidr_blocks = ["0.0.0.0/0"]
  }
}

# ---- Permissions ----

data "aws_caller_identity" "current" {}

# Machine role: lets the machine join the cluster and write logs. No access to the bucket.
data "aws_iam_policy_document" "machine_trust" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ec2.amazonaws.com"]
    }
  }
}

resource "aws_iam_role" "machine" {
  name               = "${local.name}-machine"
  assume_role_policy = data.aws_iam_policy_document.machine_trust.json
}

resource "aws_iam_role_policy_attachment" "machine" {
  role       = aws_iam_role.machine.name
  policy_arn = "arn:aws:iam::aws:policy/service-role/AmazonEC2ContainerServiceforEC2Role"
}

resource "aws_iam_instance_profile" "machine" {
  name = "${local.name}-machine"
  role = aws_iam_role.machine.name
}

# Task role: what the pipeline tasks may do. Only containers started in this account can use it.
data "aws_iam_policy_document" "task_trust" {
  statement {
    actions = ["sts:AssumeRole"]
    principals {
      type        = "Service"
      identifiers = ["ecs-tasks.amazonaws.com"]
    }
    condition {
      test     = "StringEquals"
      variable = "aws:SourceAccount"
      values   = [data.aws_caller_identity.current.account_id]
    }
  }
}

data "aws_iam_policy_document" "task" {
  statement {
    sid       = "ReadInputsAndWork"
    actions   = ["s3:GetObject"]
    resources = ["${aws_s3_bucket.data.arn}/inputs/*", "${aws_s3_bucket.data.arn}/work/*"]
  }
  statement {
    sid       = "WriteWork"
    actions   = ["s3:PutObject", "s3:PutObjectTagging", "s3:AbortMultipartUpload"]
    resources = ["${aws_s3_bucket.data.arn}/work/*"]
  }
  # Needed to copy directories such as the bwa index
  statement {
    sid       = "ListInputsAndWork"
    actions   = ["s3:ListBucket"]
    resources = [aws_s3_bucket.data.arn]
    condition {
      test     = "StringLike"
      variable = "s3:prefix"
      values   = ["inputs/*", "work/*"]
    }
  }
}

resource "aws_iam_role" "task" {
  name               = "${local.name}-task"
  assume_role_policy = data.aws_iam_policy_document.task_trust.json
}

resource "aws_iam_role_policy" "task" {
  name   = "bucket"
  role   = aws_iam_role.task.id
  policy = data.aws_iam_policy_document.task.json
}

# ---- Compute ----

resource "aws_launch_template" "machine" {
  name = local.name

  block_device_mappings {
    device_name = "/dev/xvda"
    ebs {
      volume_size           = 100
      volume_type           = "gp3"
      encrypted             = true
      delete_on_termination = true
    }
  }

  # AWS Batch containers share the network of the machine, so these settings do not
  # keep a task from using the machine role. That role therefore gets no bucket access.
  metadata_options {
    http_endpoint               = "enabled"
    http_tokens                 = "required"
    http_put_response_hop_limit = 1
  }

  tag_specifications {
    resource_type = "volume"
    tags          = local.tags
  }

  # Batch requires the MIME format. The ECS agent starts after this script.
  user_data = base64encode(<<-EOT
    MIME-Version: 1.0
    Content-Type: multipart/mixed; boundary="==BOUNDARY=="

    --==BOUNDARY==
    Content-Type: text/x-shellscript; charset="us-ascii"

    #!/bin/bash
    set -euo pipefail
    cd "$(mktemp -d)"
    dnf install -y unzip
    curl -fsS --retry 5 -o cli.zip https://awscli.amazonaws.com/awscli-exe-linux-x86_64-${local.aws_cli_version}.zip
    echo "${local.aws_cli_sha256}  cli.zip" | sha256sum -c
    unzip -q cli.zip
    ./aws/install -i /opt/aws-cli -b /opt/aws-cli/bin

    --==BOUNDARY==--
  EOT
  )
}

resource "aws_batch_compute_environment" "main" {
  name_prefix = "${local.name}-"
  type        = "MANAGED"

  compute_resources {
    type = "EC2"
    # With On-Demand machines, BEST_FIT never goes above max_vcpus
    allocation_strategy = "BEST_FIT"
    min_vcpus           = 0
    max_vcpus           = var.max_vcpus
    instance_type       = [var.instance_type]
    instance_role       = aws_iam_instance_profile.machine.arn
    subnets             = [aws_subnet.public.id]
    security_group_ids  = [aws_security_group.machine.id]
    tags                = merge(local.tags, { Name = local.name })

    ec2_configuration {
      image_type = "ECS_AL2023"
    }
    launch_template {
      launch_template_id = aws_launch_template.machine.id
      version            = aws_launch_template.machine.latest_version
    }
  }

  # The machine needs its permissions and its route until it is gone
  depends_on = [
    aws_iam_role_policy_attachment.machine,
    aws_route_table_association.public,
  ]

  lifecycle {
    create_before_destroy = true
  }
}

resource "aws_batch_job_queue" "main" {
  name     = local.name
  state    = "ENABLED"
  priority = 1
  compute_environment_order {
    order               = 1
    compute_environment = aws_batch_compute_environment.main.arn
  }
}

# ---- Settings for Nextflow ----

output "nextflow_params" {
  description = "Write this to infra/params.json and pass it with -params-file"
  value = jsonencode({
    arch          = "amd64"
    aws_region    = var.region
    aws_queue     = aws_batch_job_queue.main.name
    aws_bucket    = aws_s3_bucket.data.id
    aws_task_role = aws_iam_role.task.arn
    aws_logs      = aws_cloudwatch_log_group.tasks.name
  })
}
